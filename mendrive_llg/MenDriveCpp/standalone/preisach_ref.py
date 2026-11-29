# -*- coding: utf-8 -*-
"""
preisach_ref.py -- numpy-эталон ферритовой модели Preisach (1D) для MenDriveSim (standalone/mendrive_core.cpp)
и её связки с FDTD (TE: Ey, Hz; jm_z_right = magnetic_right). Создан 2026-11-29 при проверке гистерезиса
(REPORT_hysteresis_check_2026-11-29.md, README §14). Класс PreisachSim -- наследник fdtd1d_ref.FDTD1D.

Что повторено построчно (по mendrive_core.cpp):
  * PreisachEngine: std::mt19937(12345) + std::normal_distribution<double> (две независимые распределения
    distHc(Hc_mean, Hc_sigma), distHb(0, Hb_sigma) на одном генераторе); реализации libstdc++ (g++/Linux, docker)
    и libc++ (clang/macOS) дают РАЗНЫЕ выборки -- обе воспроизведены (rng_impl='libstdc++' | 'libc++').
    alpha_k = Hb + |Hc|, beta_k = Hb - |Hc|, weight_k = Ms/n_hyst, начальное состояние -1 (M = -Ms).
  * PreisachEngine::implicit_step: демпфированная (0.5) квазиньютоновская итерация с секущей dM/dH,
    tol = 1e-10 (выход по ячейке), фиксация реле в конце (step), n_iter = n_newton.
  * MenDriveSim::step_once для TE: Ey, rotE, Hz вне феррита, неявный шаг феррита, P_src = -sum jm*<Hz>*dx,
    p_mag = sum <Hz> dM/dt dx, p_num = sum <Hz> F_res/(4 pi dt) dx.
Ускорение (те же состояния реле, M -- через целые счётчики, а не суммой +-w; отличие ~1e-17):
  реле упорядочены по alpha и по beta; для каждой ячейки хранятся префиксные счётчики
  CdA[j] = #(-1 среди j реле с наименьшими alpha), CuB[j] = #(+1 среди j реле с наибольшими beta), так что
  пробное M(H) = M_old +- 2w*count считается за O(log n) (searchsorted), пересчёт счётчиков -- только при фиксации.
Дополнительно (FIX-HC; в C++ -- preisach_solver=exact, по умолчанию cpp): solver='exact' -- энергосогласованный неявный шаг с частичным
переключением реле на пороге (корень монотонной F(H) находится точно; невязка F_res = 0 до округления).
FIX-HC2 (2026-11-29, README §14.7): Preisach2D -- класс Preisach2DFast (векторно по ячейкам, rows-представление: одно целое K_i
на строку сетки + дробная доля fr_i реле K_i), копия PreisachEngine2D::implicit_step (cpp) и implicit_step_exact (exact);
PreisachSim(model='Preisach2D', n_grid=...).
"""
import math

import numpy as np

from fdtd1d_ref import FDTD1D, UserForceRef, gap_nodes, gap_flux, gap_momentum, txx_old, smooth_step

FP = 4 * math.pi


# ----------------------------------------------------------------------------------------------------------
# std::mt19937 и std::normal_distribution<double> (libstdc++ / libc++)
# ----------------------------------------------------------------------------------------------------------
class MT19937:
    def __init__(self, seed=5489):
        mt = [0] * 624
        mt[0] = seed & 0xffffffff
        for i in range(1, 624):
            mt[i] = (1812433253 * (mt[i - 1] ^ (mt[i - 1] >> 30)) + i) & 0xffffffff
        self.mt, self.idx = mt, 624

    def _twist(self):
        mt = self.mt
        for i in range(624):
            y = (mt[i] & 0x80000000) | (mt[(i + 1) % 624] & 0x7fffffff)
            mt[i] = mt[(i + 397) % 624] ^ (y >> 1) ^ (0x9908b0df if (y & 1) else 0)
        self.idx = 0

    def __call__(self):
        if self.idx >= 624:
            self._twist()
        y = self.mt[self.idx]; self.idx += 1
        y ^= y >> 11
        y ^= (y << 7) & 0x9d2c5680
        y ^= (y << 15) & 0xefc60000
        y ^= y >> 18
        return y & 0xffffffff


def generate_canonical(g):
    """std::generate_canonical<double, 53>(mt19937): (g1 + g2*2^32)/2^64 в double (одинаково в libstdc++ и libc++)."""
    s = float(g())
    s = s + float(g()) * 4294967296.0
    r = s / 18446744073709551616.0
    if r >= 1.0:
        r = math.nextafter(1.0, 0.0)
    return r


class NormalDist:
    """std::normal_distribution<double>(mean, sd), полярный метод Марсальи; impl = 'libstdc++' | 'libc++'."""

    def __init__(self, mean, sd, impl='libstdc++'):
        self.mean, self.sd, self.impl = float(mean), float(sd), impl
        self.saved = None

    def __call__(self, g):
        if self.saved is not None:
            r = self.saved; self.saved = None
        else:
            while True:
                x = 2.0 * generate_canonical(g) - 1.0
                y = 2.0 * generate_canonical(g) - 1.0
                r2 = x * x + y * y
                if not (r2 > 1.0 or r2 == 0.0):
                    break
            mult = math.sqrt(-2 * math.log(r2) / r2)
            if self.impl == 'libstdc++':     # bits/random.tcc: _M_saved = x*mult, return y*mult
                self.saved = x * mult; r = y * mult
            else:                            # libc++ <random>: __v_ = v*F (сохр.), return u*F
                self.saved = y * mult; r = x * mult
        return r * self.sd + self.mean


def preisach_thresholds(n_hyst, Hc_mean=1.0, Hc_sigma=0.3, Hb_sigma=0.5, impl='libstdc++', seed=12345):
    g = MT19937(seed)
    dHc = NormalDist(Hc_mean, Hc_sigma, impl); dHb = NormalDist(0.0, Hb_sigma, impl)
    al = np.empty(n_hyst); be = np.empty(n_hyst)
    for k in range(n_hyst):
        Hc = abs(dHc(g)); Hb = dHb(g)
        al[k] = Hb + Hc; be[k] = Hb - Hc
    return al, be


# ----------------------------------------------------------------------------------------------------------
# Preisach: прямая (медленная) копия C++ -- для проверки быстрой версии
# ----------------------------------------------------------------------------------------------------------
class PreisachNaive:
    def __init__(self, alpha, beta, Ms, n_cells):
        self.al, self.be = alpha, beta; self.n = alpha.size
        self.w = Ms / self.n
        self.S = -np.ones((n_cells, self.n), dtype=np.int8)

    def trial(self, c, H_old, H_new):
        s = self.S[c].copy()
        if H_new >= H_old:
            s[H_new >= self.al] = 1
        else:
            s[H_new <= self.be] = -1
        return self.w * float(np.sum(s.astype(float))), s

    def implicit_step(self, c, H_old, M_old, rhs, leak, n_iter, tol=1e-10):
        H_new = H_old - rhs
        for _ in range(n_iter):
            M_new, _ = self.trial(c, H_old, H_new)
            F = H_new - H_old + FP * (M_new - M_old) + leak * H_new + rhs
            dMdH = (M_new - M_old) / (H_new - H_old + 1e-15)
            delta = F / (1.0 + FP * dMdH + leak)
            H_new -= 0.5 * delta
            if abs(delta) < tol:
                break
        M_new, s = self.trial(c, H_old, H_new)
        self.S[c] = s
        return H_new, M_new


# ----------------------------------------------------------------------------------------------------------
# Preisach: быстрая векторизованная версия (по ячейкам феррита)
# ----------------------------------------------------------------------------------------------------------
class PreisachFast:
    def __init__(self, alpha, beta, Ms, n_cells):
        n = alpha.size; self.n = n; self.nc = n_cells
        self.Ms = Ms; self.w = Ms / n
        self.pa = np.argsort(alpha, kind='stable')            # alpha-порядок хранения
        self.al_s = alpha[self.pa]
        self.be_in_a = beta[self.pa]
        ob = np.argsort(-self.be_in_a, kind='stable')          # позиции (в alpha-порядке) по убыванию beta
        self.ob = ob
        self.be_desc = self.be_in_a[ob]
        self.be_asc = self.be_desc[::-1].copy()
        self.S = -np.ones((n_cells, n), dtype=np.float64)     # состояние в alpha-порядке (+-1; exact: дробное)
        self.npl = np.zeros(n_cells)                           # sum (1+s)/2 -- «число» реле в +1
        self.ar = np.arange(n)
        self._recount(np.arange(n_cells))

    def M_of(self, npl):
        return self.w * (2.0 * npl - self.n)

    def _recount(self, rows):
        S = self.S[rows]
        z = np.zeros((rows.size, 1))
        self.CdA = getattr(self, 'CdA', np.zeros((self.nc, self.n + 1)))
        self.CuB = getattr(self, 'CuB', np.zeros((self.nc, self.n + 1)))
        self.CdA[rows] = np.concatenate([z, np.cumsum(0.5 * (1.0 - S), axis=1)], axis=1)
        self.CuB[rows] = np.concatenate([z, np.cumsum(0.5 * (1.0 + S[:, self.ob]), axis=1)], axis=1)

    def counts(self, H_new):
        ja = np.searchsorted(self.al_s, H_new, side='right')          # #(alpha <= H)
        jb = self.n - np.searchsorted(self.be_asc, H_new, side='left') # #(beta >= H)
        r = np.arange(self.nc)
        return ja, jb, self.CdA[r, ja], self.CuB[r, jb]

    def trial_npl(self, H_old, H_new):
        rising = H_new >= H_old
        _, _, cu, cd = self.counts(H_new)
        return np.where(rising, self.npl + cu, self.npl - cd)

    def commit(self, H_old, H_new):
        rising = H_new >= H_old
        ja, jb, cu, cd = self.counts(H_new)
        up = rising & (cu > 0); dn = (~rising) & (cd > 0)
        rows = np.nonzero(up | dn)[0]
        if rows.size:
            S = self.S[rows]
            mu = (self.ar[None, :] < ja[rows, None]) & up[rows, None]
            md = (self.be_in_a[None, :] >= H_new[rows, None]) & dn[rows, None]
            S = np.where(mu, 1.0, np.where(md, -1.0, S))
            self.S[rows] = S
            self._recount(rows)
        self.npl = np.where(rising, self.npl + cu, self.npl - cd)
        return self.M_of(self.npl)

    def implicit_step(self, H_old, M_old, rhs, leak, n_iter, tol=1e-10):
        """Векторная копия PreisachEngine::implicit_step (C++)."""
        H_new = H_old - rhs
        active = np.ones(H_old.size, dtype=bool)
        for _ in range(n_iter):
            M_new = self.M_of(self.trial_npl(H_old, H_new))
            F = H_new - H_old + FP * (M_new - M_old) + leak * H_new + rhs
            dMdH = (M_new - M_old) / (H_new - H_old + 1e-15)
            delta = F / (1.0 + FP * dMdH + leak)
            H_new = np.where(active, H_new - 0.5 * delta, H_new)
            active &= ~(np.abs(delta) < tol)
            if not active.any():
                break
        M_new = self.commit(H_old, H_new)
        return H_new, M_new

    # ---------------- FIX-HC: энергосогласованный шаг (частичное переключение на пороге) ----------------
    def implicit_step_exact(self, H_old, M_old, rhs, leak):
        """Корень F(H) = (1+leak) H - H_old + 4 pi (M(H) - M_old) + rhs = 0, M(H) -- по правилу реле
        с направлением sign(H - H_old). F монотонна по H; если корень попадает на скачок (реле на пороге),
        реле переключается частично (s in (-1, 1)) так, что F = 0 точно. В пределе n_hyst -> inf это та же
        модель Прейзаха; невязка неявного шага (P_num) исчезает."""
        nc, n, w = self.nc, self.n, self.w
        a1 = 1.0 + leak
        b = H_old - rhs                         # F(H) = a1*H - b + 4 pi (M(H) - M_old)
        Hlin = b / a1                           # корень без переключений
        H_new = Hlin.copy()
        rising = Hlin >= H_old
        r = np.arange(nc)
        # --- подъём: F_j(H) = a1 H - b + 8 pi w CdA[j] для alpha_j <= H < alpha_{j+1} (j реле с наим. alpha)
        idx = np.nonzero(rising)[0]
        if idx.size:
            C = self.CdA[idx]                                   # (k, n+1)
            Hj = (b[idx, None] - 2 * FP * w * C) / a1            # корень при j включённых (по префиксу)
            lo = np.concatenate([np.full((idx.size, 1), -np.inf), np.broadcast_to(self.al_s, (idx.size, n))], axis=1)
            hi = np.concatenate([np.broadcast_to(self.al_s, (idx.size, n)), np.full((idx.size, 1), np.inf)], axis=1)
            ok = (Hj >= lo) & (Hj < hi)
            has = ok.any(axis=1)
            jv = np.argmax(ok, axis=1)
            Hn = np.where(has, Hj[np.arange(idx.size), jv], np.nan)
            # корень на скачке: F(alpha_j^-) < 0 <= F(alpha_j^+)  -> H = alpha_j, реле j включено частично
            # (j от 1: с префиксом j-1 корень >= alpha_j, с префиксом j корень < alpha_j)
            nojump = has
            if (~nojump).any():
                q = np.nonzero(~nojump)[0]
                Cq = C[q]; bq = b[idx[q]]
                # F на alpha_j с префиксом (j-1): a1*al_j - b + 8 pi w C[j-1]; ищем j: <0 и с C[j] >= 0
                Fm = a1 * self.al_s[None, :] - bq[:, None] + 2 * FP * w * Cq[:, :-1]
                Fp = a1 * self.al_s[None, :] - bq[:, None] + 2 * FP * w * Cq[:, 1:]
                jj = np.argmax((Fm < 0) & (Fp >= 0), axis=1)
                Hn[q] = self.al_s[jj]
                self._partial_up(idx[q], jj, Fm[np.arange(q.size), jj], Fp[np.arange(q.size), jj])
            H_new[idx] = Hn
        idx = np.nonzero(~rising)[0]
        if idx.size:
            C = self.CuB[idx]                                   # j реле с наиб. beta: +1 -> -1
            Hj = (b[idx, None] + 2 * FP * w * C) / a1
            # j выключенных: beta_desc[j-1] >= H > beta_desc[j]
            up_b = np.concatenate([np.full((idx.size, 1), np.inf), np.broadcast_to(self.be_desc, (idx.size, n))], axis=1)
            lo_b = np.concatenate([np.broadcast_to(self.be_desc, (idx.size, n)), np.full((idx.size, 1), -np.inf)], axis=1)
            ok = (Hj <= up_b) & (Hj > lo_b)
            has = ok.any(axis=1)
            jv = np.argmax(ok, axis=1)
            Hn = np.where(has, Hj[np.arange(idx.size), jv], np.nan)
            if (~has).any():
                q = np.nonzero(~has)[0]
                Cq = C[q]; bq = b[idx[q]]
                Fm = a1 * self.be_desc[None, :] - bq[:, None] - 2 * FP * w * Cq[:, :-1]   # до выключения j-го
                Fp = a1 * self.be_desc[None, :] - bq[:, None] - 2 * FP * w * Cq[:, 1:]    # после
                jj = np.argmax((Fm > 0) & (Fp <= 0), axis=1)
                Hn[q] = self.be_desc[jj]
                self._partial_dn(idx[q], jj, Fm[np.arange(q.size), jj], Fp[np.arange(q.size), jj])
            H_new[idx] = Hn
        # фиксация целых переключений (частичные уже внесены в S и счётчики; commit их не трогает:
        # реле на пороге alpha_j при H = alpha_j и rising уже в части +1 -> commit включил бы его полностью,
        # поэтому для «скачковых» ячеек commit выполняется по префиксу j-1, см. _partial_*)
        M_new = self._commit_exact(H_old, H_new)
        return H_new, M_new

    def _partial_up(self, rows, jj, Fm, Fp):
        # доля f включения реле jj: F = Fm + f*(Fp - Fm) = 0
        f = -Fm / (Fp - Fm)
        self._pend = getattr(self, '_pend', {})
        for r_, j_, f_ in zip(rows, jj, f):
            self._pend[int(r_)] = ('up', int(j_), float(f_))

    def _partial_dn(self, rows, jj, Fm, Fp):
        f = Fm / (Fm - Fp)
        self._pend = getattr(self, '_pend', {})
        for r_, j_, f_ in zip(rows, jj, f):
            self._pend[int(r_)] = ('dn', int(j_), float(f_))

    def _commit_exact(self, H_old, H_new):
        pend = getattr(self, '_pend', {})
        rising = H_new >= H_old
        rows = []
        for c in range(self.nc):
            if c in pend:
                kind, j, f = pend[c]
                if kind == 'up':          # реле alpha-порядка 0..j-1 -> +1, реле j: s += f*(1-s)
                    s = self.S[c]; s[:j] = 1.0; s[j] = s[j] + f * (1.0 - s[j])
                else:                     # реле beta-desc 0..j-1 -> -1, реле ob[j]: s -= f*(1+s)
                    s = self.S[c]; s[self.ob[:j]] = -1.0; k = self.ob[j]; s[k] = s[k] - f * (1.0 + s[k])
                rows.append(c)
            else:
                ja = np.searchsorted(self.al_s, H_new[c], side='right')
                if rising[c]:
                    if self.CdA[c, ja] > 0:
                        self.S[c, :ja] = 1.0; rows.append(c)
                else:
                    jb = self.n - np.searchsorted(self.be_asc, H_new[c], side='left')
                    if self.CuB[c, jb] > 0:
                        self.S[c, self.ob[:jb]] = -1.0; rows.append(c)
        self._pend = {}
        if rows:
            rows = np.array(rows)
            self._recount(rows)
            self.npl[rows] = np.sum(0.5 * (1.0 + self.S[rows]), axis=1)
        return self.M_of(self.npl)

    # ---------------- состояние ----------------
    def get_state(self):
        return dict(pr_S=self.S.copy(), pr_npl=self.npl.copy())

    def set_state(self, d):
        self.S = d['pr_S'].copy(); self.npl = d['pr_npl'].copy()
        self._recount(np.arange(self.nc))


# ----------------------------------------------------------------------------------------------------------
# FIX-HC2: Preisach2D (PreisachEngine2D) -- векторно по ячейкам феррита, rows-представление
# ----------------------------------------------------------------------------------------------------------
class Preisach2DGrid:
    """Сетка PreisachEngine2D (mendrive_core.cpp): пары (hc_i, hi_j), alpha_ij = hi_j + hc_i, beta_ij = hi_j - hc_i,
    вес w_ij = w_hc[i] w_hi[j] scale, scale = Ms / sum w_hc w_hi (порядок суммирования -- i внешний, j внутренний)."""

    def __init__(self, Ms=1.0, Hc_mean=1.0, Hc_sigma=0.3, Hb_sigma=0.5, n_grid=21):
        n = int(n_grid)
        if n < 1:
            raise ValueError('n_grid >= 1')
        self.n, self.Ms = n, float(Ms)
        hc_lo = max(0.0, Hc_mean - 4 * Hc_sigma); hc_hi = Hc_mean + 4 * Hc_sigma
        hi_lo = -4 * Hb_sigma; hi_hi = 4 * Hb_sigma
        f = np.arange(n) / (n - 1) if n > 1 else np.zeros(1)
        self.hc = hc_lo + (hc_hi - hc_lo) * f
        self.hi = hi_lo + (hi_hi - hi_lo) * f
        self.hi_lo = hi_lo
        self.dhi = (hi_hi - hi_lo) / (n - 1) if n > 1 else 0.0
        zc = (self.hc - Hc_mean) / Hc_sigma; zb = (self.hi - 0.0) / Hb_sigma
        self.w_hc = np.exp((-0.5 * zc) * zc); self.w_hi = np.exp((-0.5 * zb) * zb)
        wsum = float(np.cumsum((self.w_hc[:, None] * self.w_hi[None, :]).ravel())[-1])   # последовательно, как в C++
        self.scale = self.Ms / wsum
        self.S_hi = np.concatenate([[0.0], np.cumsum(self.w_hi)])
        self.S_tot = float(self.S_hi[n])
        self.A = self.hi[None, :] + self.hc[:, None]          # alpha_ij (строка i -- hc_i)
        self.B = self.hi[None, :] - self.hc[:, None]          # beta_ij
        inf = np.full((n, 1), np.inf)
        self.Ap = np.concatenate([-inf, self.A, inf], axis=1)  # Ap[i, g+1] = A[i, g]
        self.Bp = np.concatenate([-inf, self.B, inf], axis=1)
        self.w_hi_pad = np.concatenate([self.w_hi, [0.0]])
        self.rows = np.arange(n)[None, :]

    def count_up(self, H):
        """#{j: H >= alpha_ij} для каждой строки (как PreisachEngine2D::count_up); H -- (m,), результат (m, n)."""
        n = self.n; Hc = H[:, None]
        if self.dhi > 0:
            with np.errstate(invalid='ignore'):
                x = (Hc - self.hc[None, :] - self.hi_lo) / self.dhi
                g = np.where(~(x > -1), 0.0, np.where(x >= n, float(n), np.floor(np.where(np.isfinite(x), x, 0.0)) + 1))
            g = np.clip(g.astype(np.int64), 0, n)
        else:
            g = np.zeros((H.size, n), dtype=np.int64)
        while True:
            inc = (g < n) & (Hc >= self.Ap[self.rows, g + 1])
            if not inc.any():
                break
            g = g + inc
        while True:
            dec = (g > 0) & ~(Hc >= self.Ap[self.rows, g])
            if not dec.any():
                break
            g = g - dec
        return g

    def first_dn(self, H):
        """Наименьшее j с H <= beta_ij (как PreisachEngine2D::first_dn)."""
        n = self.n; Hc = H[:, None]
        if self.dhi > 0:
            with np.errstate(invalid='ignore'):
                x = (Hc + self.hc[None, :] - self.hi_lo) / self.dhi
                g = np.where(~(x > 0), 0.0, np.where(x >= n, float(n), np.ceil(np.where(np.isfinite(x), x, 0.0))))
            g = np.clip(g.astype(np.int64), 0, n)
        else:
            g = np.full((H.size, n), n, dtype=np.int64)
        while True:
            dec = (g > 0) & (Hc <= self.Bp[self.rows, g])
            if not dec.any():
                break
            g = g - dec
        while True:
            inc = (g < n) & ~(Hc <= self.Bp[self.rows, g + 1])
            if not inc.any():
                break
            g = g + inc
        return g

    def M_rows(self, K, fr=None):
        """M = scale * sum_i w_hc[i] (2 (S_hi[K_i] + fr_i w_hi[K_i]) - S_tot); сумма последовательная (как acc в C++)."""
        s = self.S_hi[K]
        if fr is not None:
            s = s + np.where(fr != 0.0, fr * self.w_hi_pad[K], 0.0)
        terms = self.w_hc[None, :] * (2 * s - self.S_tot)
        return np.cumsum(terms, axis=1)[:, -1] * self.scale


class Preisach2DFast(Preisach2DGrid):
    """Состояние ячейки c: K[c, i] -- реле j < K включены (+1), fr[c, i] in [0,1) -- доля включения реле j = K (только exact),
    остальные -1. Для preisach_solver=cpp fr == 0 всегда; состояния реле те же, что у PR2D_ROWS/PR2D_BITS в C++."""

    def __init__(self, Ms, Hc_mean, Hc_sigma, Hb_sigma, n_grid, n_cells):
        super().__init__(Ms, Hc_mean, Hc_sigma, Hb_sigma, n_grid)
        self.nc = n_cells
        self.K = np.zeros((n_cells, self.n), dtype=np.int64)
        self.fr = np.zeros((n_cells, self.n))

    def M_of(self):
        return self.M_rows(self.K, self.fr)

    def trial(self, H_old, H_new):
        rising = H_new >= H_old
        kn = np.where(rising[:, None], np.maximum(self.K, self.count_up(H_new)), np.minimum(self.K, self.first_dn(H_new)))
        return self.M_rows(kn), kn

    def commit(self, H_old, H_new):
        M, kn = self.trial(H_old, H_new)
        self.K = kn; self.fr[:] = 0.0
        return M

    def implicit_step(self, H_old, M_old, rhs, leak, n_iter, tol=1e-10):
        """Векторная копия PreisachEngine2D::implicit_step (cpp: демпфированная 0.5 секущая, реле целиком)."""
        H_new = H_old - rhs
        active = np.ones(H_old.size, dtype=bool)
        for _ in range(n_iter):
            M_new, _ = self.trial(H_old, H_new)
            F = H_new - H_old + FP * (M_new - M_old) + leak * H_new + rhs
            with np.errstate(divide='ignore', invalid='ignore'):
                dMdH = (M_new - M_old) / (H_new - H_old + 1e-15)
            dMdH = np.where(np.isnan(dMdH) & (M_new == M_old), 0.0, dMdH)   # FIX-HC2: 0/0 -> 0 (иначе NaN/blow-up)
            with np.errstate(invalid='ignore'):
                delta = F / (1.0 + FP * dMdH + leak)
            H_new = np.where(active, H_new - 0.5 * delta, H_new)
            active &= ~(np.abs(delta) < tol)
            if not active.any():
                break
        M_new, kn = self.trial(H_old, H_new)
        self.K = kn
        return H_new, M_new

    # ---------------- FIX-HC2: энергосогласованный шаг (частичное переключение реле на пороге) ----------------
    def implicit_step_exact(self, H_old, M_old, rhs, leak):
        """Корень F(H) = (1+leak) H - b + 4 pi (M(H) - M_old) = 0, b = H_old - rhs. M(H) -- лестница по порогам alpha_ij
        (подъём, H >= H_old) или beta_ij (спад); кандидаты -- реле с порогом между H_old и b/(1+leak), в порядке
        возрастания alpha / убывания beta (при равенстве -- по строке i). Корень на скачке -> реле на пороге включается
        (выключается) частично. Копия PreisachEngine2D::exact_core (C++); P_num = 0 до округления."""
        nc, n = self.nc, self.n
        K, fr = self.K, self.fr
        a1 = 1.0 + leak
        b = H_old - rhs
        H = b / a1
        rising = H >= H_old
        c8 = 8 * math.pi * self.scale
        cu = self.count_up(H); fd = self.first_dn(H)
        top = K - 1 + (fr > 0)
        m = np.where(rising[:, None], np.maximum(cu - K, 0), np.maximum(top - fd + 1, 0))
        flat = m.ravel(); tot = int(flat.sum())
        if tot:
            pid = np.repeat(np.arange(nc * n), flat)
            start = np.cumsum(flat) - flat
            t = np.arange(tot) - np.repeat(start, flat)
            c = pid // n; i = pid % n
            r = rising[c]
            K0 = K[c, i]; f0 = fr[c, i]
            j = np.where(r, K0 + t, top[c, i] - t)
            first = t == 0
            fold = np.where(r & first, f0, 0.0)                                     # доля включения до шага (подъём)
            dd = np.where(r, np.where(first, 1.0 - f0, 1.0), np.where(first & (f0 > 0), f0, 1.0))
            thr = np.where(r, self.A[i, j], self.B[i, j])
            dF = c8 * (self.w_hc[i] * self.w_hi[j]) * dd
            o = np.lexsort((i, np.where(r, thr, -thr), c))
            c, i, j, thr, dF, dd, fold, r = c[o], i[o], j[o], thr[o], dF[o], dd[o], fold[o], r[o]
            cnt = np.bincount(c, minlength=nc); cst = np.cumsum(cnt) - cnt
            rank = np.arange(tot) - cst[c]
            mm = int(cnt.max())
            THR = np.zeros((nc, mm)); DF = np.zeros((nc, mm)); VAL = np.zeros((nc, mm), dtype=bool)
            THR[c, rank] = thr; DF[c, rank] = dF; VAL[c, rank] = True
            cum = np.cumsum(DF, axis=1)
            cprev = np.concatenate([np.zeros((nc, 1)), cum[:, :-1]], axis=1)          # acc перед реле k
            sg = np.where(rising, 1.0, -1.0)[:, None]
            Hprev = (b[:, None] - sg * cprev) / a1                                     # H перед реле k
            Fm = a1 * THR - b[:, None] + sg * cprev
            Fp = Fm + sg * DF
            stop = np.where(rising[:, None], THR > Hprev, THR < Hprev)
            part = np.where(rising[:, None], Fp >= 0, Fp <= 0)
            ev = VAL & (stop | part)
            has = ev.any(axis=1)
            kst = np.where(has, np.argmax(ev, axis=1), cnt)                            # число полных переключений
            rr = np.arange(nc)
            Hend = (b - sg[:, 0] * cum[rr, np.maximum(cnt - 1, 0)] * (cnt > 0)) / a1   # все кандидаты переключены
            kk = np.minimum(kst, mm - 1)
            Hk = np.where(kst < cnt, Hprev[rr, kk], Hend)
            ispart = has & ~stop[rr, kk] & (kst < cnt)
            Hk = np.where(ispart, THR[rr, kk], Hk)
            H = np.where(cnt > 0, Hk, H)
            # полные переключения
            full = rank < kst[c]
            if full.any():
                fi = c[full] * n + i[full]; fj = j[full]; fu = r[full]
                Kf = K.reshape(-1)
                np.maximum.at(Kf, fi[fu], fj[fu] + 1)
                np.minimum.at(Kf, fi[~fu], fj[~fu])
                fr.reshape(-1)[fi] = 0.0
            # частичное переключение (не более одного реле на ячейку)
            pc = np.nonzero(ispart)[0]
            if pc.size:
                sel = np.nonzero(np.isin(c, pc) & (rank == kst[c]))[0]
                cc = c[sel]; ii = i[sel]; jj = j[sel]; ru = r[sel]
                Fmk = Fm[cc, kst[cc]]; DFk = DF[cc, kst[cc]]
                f = np.clip(np.where(ru, -Fmk / DFk, Fmk / DFk), 0.0, 1.0)
                fn = np.where(ru, fold[sel] + f * dd[sel], dd[sel] * (1.0 - f))
                K[cc, ii] = np.where(fn >= 1.0, jj + 1, jj)
                fr[cc, ii] = np.where(fn >= 1.0, 0.0, fn)
        return H, self.M_of()

    def init_exact(self):
        """Как PreisachEngine2D::init_exact: K_i = count_up(i, 0) (реле с alpha <= 0 включены), fr = 0."""
        self.K = np.maximum(self.K, self.count_up(np.zeros(self.nc))); self.fr[:] = 0.0
        return self.M_of()

    # ---------------- состояние ----------------
    def get_state(self):
        return dict(pr2_K=self.K.copy(), pr2_fr=self.fr.copy())

    def set_state(self, d):
        self.K = np.array(d['pr2_K'], dtype=np.int64); self.fr = np.array(d['pr2_fr'], dtype=float)


# ----------------------------------------------------------------------------------------------------------
# FDTD + Preisach (TE, jm_z_right) -- копия MenDriveSim::step_once (ferrite_model = Preisach)
# ----------------------------------------------------------------------------------------------------------
class PreisachSim(FDTD1D):
    def __init__(self, N=160, a=0.2, h_l=0.2, h_r=0.2, dt_frac=0.1, sigma_e_left=3.0, skin_depth=0.06,
                 Ms=1.0, n_hyst_pr=2001, Hc_mean_pr=1.0, Hc_sigma_pr=0.3, Hb_sigma_pr=0.5, sigma_m_leak_pr=3.0,
                 n_newton=20, rng_impl='libstdc++', solver='cpp', ramp_shape='linear', dt_override=0.0,
                 excitation_mode='jm_z_right', model='Preisach', n_grid=21):
        super().__init__(N=N, a=a, h_l=h_l, h_r=h_r, dt_frac=dt_frac, excitation_mode=excitation_mode,
                         polarization='auto', sigma_e_left=sigma_e_left, skin_depth=skin_depth,
                         ramp_shape=ramp_shape, dt_override=dt_override)
        assert self.upd_TE and not self.upd_TM and self.kind == 'm' and self.comp == 'z'
        self.fer = np.nonzero(self.rightB)[0]
        self.model = model
        if model == 'Preisach2D':   # FIX-HC2: PreisachEngine2D (n_grid узлов на ось, rows-представление)
            self.pr = Preisach2DFast(Ms, Hc_mean_pr, Hc_sigma_pr, Hb_sigma_pr, n_grid, self.fer.size)
        else:
            al, be = preisach_thresholds(n_hyst_pr, Hc_mean_pr, Hc_sigma_pr, Hb_sigma_pr, rng_impl)
            self.alpha, self.beta = al, be
            self.pr = PreisachFast(al, be, Ms, self.fer.size)
        self.prM = np.full(self.fer.size, -Ms)
        self.leak = FP * sigma_m_leak_pr * self.dt
        self.sigma_m_pr = sigma_m_leak_pr
        self.n_newton, self.solver = n_newton, solver
        self.sig_e_A = np.where(self.leftA, sigma_e_left, 0.0)
        self.p_mag = 0.0; self.p_num = 0.0
        if solver == 'exact':
            # согласованное начальное состояние: реле с alpha <= 0 включены (C++ делает то же на 1-м шаге при H = 0)
            z0 = np.zeros(self.fer.size)
            self.prM = self.pr.commit(z0, z0)
        self.Mz = np.zeros(N); self.Mz[self.fer] = self.prM

    def step(self, omega0, amp, ramp_periods, T):
        dt, dx, N = self.dt, self.dx, self.N
        ramp = min(1.0, self.t / (ramp_periods * T))
        if self.ramp_shape == 'cos2':
            ramp = smooth_step(self.t / (ramp_periods * T))
        s = amp * ramp * math.sin(omega0 * self.t)
        jm = s * self.src_c
        self.j = jm
        self.Ey_prev = self.Ey
        Ey_new = np.zeros(N + 1)
        Ey_new[1:N] = self.Ca_e[1:N] * self.Ey[1:N] - self.Cb_e[1:N] * (self.Hz[1:] - self.Hz[:-1])
        self.Ey = Ey_new
        rotE = (self.Ey[1:] - self.Ey[:-1]) / dx
        Hz_new = self.Hz - dt * rotE - dt * 4 * math.pi * jm
        f = self.fer
        H_old = self.Hz[f]; M_old = self.prM
        rhs = dt * rotE[f] + dt * 4 * math.pi * jm[f]
        if self.solver == 'exact':
            H_f, M_new = self.pr.implicit_step_exact(H_old, M_old, rhs, self.leak)
        else:
            H_f, M_new = self.pr.implicit_step(H_old, M_old, rhs, self.leak, self.n_newton)
        Hav = 0.5 * (H_old + H_f)
        self.p_mag = float(np.sum(Hav * (M_new - M_old) / dt * dx))
        F_res = H_f - H_old + 4 * math.pi * (M_new - M_old) + self.leak * H_f + rhs
        self.p_num = float(np.sum(Hav * F_res / (4 * math.pi * dt) * dx))
        Hz_new[f] = H_f
        self.prM = M_new
        P_m = -float(np.sum(jm * 0.5 * (self.Hz + Hz_new) * dx))
        self.Hz_prev = self.Hz; self.Hz = Hz_new
        self.Mz = np.zeros(N); self.Mz[f] = self.prM
        self.t += dt
        return P_m

    def diss_parts(self):
        pe = float(np.sum(self.sig_e_A * (self.Ey ** 2 + self.Ez ** 2) * self.dx))
        pm = self.sigma_m_pr * float(np.sum((self.Hy[self.fer] ** 2 + self.Hz[self.fer] ** 2) * self.dx))
        return pe, pm, self.p_mag

    def field_energy(self):
        return float((np.sum(self.Ey ** 2 + self.Ez ** 2) + np.sum(self.Hy ** 2 + self.Hz ** 2)) * self.dx / (8 * math.pi))

    # ---------------- состояние для чекпойнтов (.npz) ----------------
    def get_state(self):
        d = dict(Ey=self.Ey, Ez=self.Ez, Hy=self.Hy, Hz=self.Hz, Ey_prev=self.Ey_prev, Ez_prev=self.Ez_prev,
                 Hy_prev=self.Hy_prev, Hz_prev=self.Hz_prev, prM=self.prM, t=np.array(self.t),
                 p_mag=np.array(self.p_mag), p_num=np.array(self.p_num))
        d.update(self.pr.get_state())
        return {k: np.array(v, copy=True) for k, v in d.items()}

    def set_state(self, d):
        for k in ('Ey', 'Ez', 'Hy', 'Hz', 'Ey_prev', 'Ez_prev', 'Hy_prev', 'Hz_prev', 'prM'):
            setattr(self, k, np.array(d[k], dtype=float))
        self.t = float(d['t']); self.p_mag = float(d['p_mag']); self.p_num = float(d['p_num'])
        self.pr.set_state(d)
        self.Mz = np.zeros(self.N); self.Mz[self.fer] = self.prM


class UserForcePreisach(UserForceRef):
    """UserForceRef с M из модели Preisach (Mz в ферритовых ячейках), как MenDriveSim::magnetization_B."""

    def mag(self):
        s = self.sim
        My = (s.mu_yB - 1) * s.Hy / (4 * math.pi)
        Mz = s.Mz.copy() if hasattr(s, 'Mz') else (s.mu_zB - 1) * s.Hz / (4 * math.pi)
        return My, Mz


def sync_dt(N, omega0, dt_frac=0.1, a=0.2, h_l=0.2, h_r=0.2):
    """Как synced_dt в main.cpp: dt = T/ceil(T/(dt_frac*dx) - 1e-9)."""
    dx = ((a + h_r) - (-(a + h_l))) / N
    T = 2 * math.pi / omega0
    spp = max(1.0, math.ceil(T / (dt_frac * dx) - 1e-9))
    return T / spp
