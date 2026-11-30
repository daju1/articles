#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
tests/test_hyst_check.py -- проверки numpy-эталона Preisach (preisach_ref.py) и FIX-HC (README §14,
REPORT_hysteresis_check_2026-11-29.md). Без компилятора выполняются пп. 1-5; п. 6 -- только если собран ./mendrive.
  1) std::mt19937(12345): эталонные выходы; пороги реле -- libstdc++ (docker/g++).
  2) быстрая векторная Preisach == прямая копия PreisachEngine::implicit_step (бит-в-бит, 3000 шагов, 6 ячеек).
  3) PreisachSim воспроизводит Preisach_magnetic из make test (log_3.txt): N=40, n_hyst_pr=201, n_newton=4, amp=1,
     omega0=3, 12 периодов, запись с 4-го: dTxx_avg, P_avg, Pdiss_avg до 1e-9, P_src_avg, P_num до 1e-6 (печать 7 знаков).
  4) preisach_solver=exact: невязка F_res < 1e-12, инвариант реле, 0 <= |s| <= 1; построчная Python-копия
     C++-функции PreisachEngine::implicit_step_exact совпадает с векторной numpy-версией (<1e-12).
  5) FIX-HC n_steps: при period_sync число шагов = n*spp (без потери шага).
  6) ./mendrive preisach_solver=exact (N=40, n_hyst_pr=201, amp=5) против numpy: P_src_avg, Pdiss_H_dMdt до 1e-7,
     |P_num_residual| < 1e-12 * P_src.
FIX-HC2 (Preisach2D, README §14.5):
  7а) построчная Python-копия PreisachEngine2D (count_up/first_dn/eval_rows/eval_bits/implicit_step и FIX-HC2
     exact_core/implicit_step_exact rows+bits) == векторная numpy-версия preisach_ref.Preisach2DFast (cpp и exact):
     состояния реле совпадают, |dH|, |dM| < 1e-12; exact: |F_res| < 1e-12, инвариант «префикс + одно дробное реле»,
     реле с alpha < H включены, с beta > H выключены.
  7б) exact в FDTD (N=40, n_grid=21, amp=5 и 30): |P_num|/P_src < 1e-12, (P_src - P_diss)/P_src -- O(dt), как у cpp
     после учёта P_num; cpp (n_newton=20) для сравнения: P_num/P_{H dM/dt} ~ 0.9.
  7в) cpp по умолчанию -- прежний: numpy-порт воспроизводит Preisach2D из make test (log_3.txt: N=40, n_grid=21,
     n_newton=4, amp=5) до 1e-9; в mendrive_core.cpp относительно backup_before_p2d_exact/ нет удалённых строк, кроме
     оценки памяти state_bytes (все правки FIX-HC2 -- добавления под preisach_solver=exact и защита 0/0 -> NaN).
  8) ./mendrive Preisach2D (rows и bits): по умолчанию -- числа make test (log_3.txt) до 1e-9; preisach_solver=exact --
     |P_num_residual| < 1e-12 P_src и P_src против numpy до 1e-7.
Запуск: python3 tests/test_hyst_check.py   (из каталога standalone/)
"""
import bisect
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import preisach_ref as PR   # noqa: E402
from fdtd1d_ref import txx_old   # noqa: E402

OK = True


def flag(c):
    global OK
    OK &= bool(c)
    return 'OK' if c else 'FAIL'


def test_rng():
    print('--- 1) mt19937 / пороги реле')
    g = PR.MT19937(5489); a = [g() for _ in range(2)]
    g = PR.MT19937(5489)
    for _ in range(9999):
        g()
    b = g()
    print(f'   mt19937(5489): {a}, 10000-й = {b}  [{flag(a == [3499211612, 581869302] and b == 4123659995)}]')
    al, be = PR.preisach_thresholds(201)
    print(f'   libstdc++: alpha[0:3] = {al[:3]}, min alpha = {al.min():.6f}, реле с alpha<0: {(al < 0).sum()}  '
          f'[{flag(abs(al[0] - 1.5787507) < 1e-6 and (al < 0).sum() == 7)}]')


def test_fast_vs_naive():
    print('--- 2) векторная Preisach против прямой копии C++')
    rng = np.random.default_rng(1)
    al, be = PR.preisach_thresholds(201)
    nc = 6
    fast = PR.PreisachFast(al, be, 1.0, nc); naive = PR.PreisachNaive(al, be, 1.0, nc)
    H = np.zeros(nc); Mf = np.full(nc, -1.0); Mn = np.full(nc, -1.0)
    dM = dH = 0.0; same = True
    for step in range(3000):
        rhs = -0.15 * np.sin(0.01 * step * np.arange(1, nc + 1)) + 0.01 * rng.standard_normal(nc)
        Hf, Mf2 = fast.implicit_step(H, Mf, rhs, 0.02, 8)
        Hn = np.zeros(nc); Mn2 = np.zeros(nc)
        for c in range(nc):
            Hn[c], Mn2[c] = naive.implicit_step(c, H[c], Mn[c], rhs[c], 0.02, 8)
        dM = max(dM, float(np.abs(Mf2 - Mn2).max())); dH = max(dH, float(np.abs(Hf - Hn).max()))
        same &= np.array_equal(naive.S[:, fast.pa].astype(float), fast.S)
        H, Mf, Mn = Hf, Mf2, Mn2
    print(f'   max|dM| = {dM:.1e}, max|dH| = {dH:.1e}, состояния реле совпадают: {same}  [{flag(dM == 0 and dH == 0 and same)}]')


def run_window(sim, omega0, amp, nper, rec, ramp_periods=2.0, last_frac=0.5):
    """Средние по окну как в main.cpp/compare_ctypes.metrics (период записи spp = round(T/dt))."""
    T = 2 * math.pi / omega0; dt = sim.dt
    nsteps = int(nper * T / dt); rs = int(rec * T / dt)
    spp = max(1, int(round(T / dt))); nrec = nsteps - rs
    n_use = min(max(1, int(max(1, nrec // spp) * last_frac)) * spp, nrec)
    iLA = int(np.argmin(np.abs(sim.xA + sim.a))); iRA = int(np.argmin(np.abs(sim.xA - sim.a)))
    acc = {k: [] for k in ('dTxx', 'P', 'Psrc', 'Pdiss', 'Pnum', 'Pmag')}
    for n in range(nsteps):
        P = sim.step(omega0, amp, ramp_periods, T)
        if n >= nsteps - n_use:
            pe, pm, pg = sim.diss_parts()
            acc['dTxx'].append(txx_old(sim, iRA) - txx_old(sim, iLA)); acc['P'].append(P / dt); acc['Psrc'].append(P)
            acc['Pdiss'].append(pe + pm + pg); acc['Pnum'].append(sim.p_num); acc['Pmag'].append(pg)
    return {k: float(np.mean(v)) for k, v in acc.items()}, nrec


def test_regression():
    print('--- 3) Preisach_magnetic (make test, log_3.txt): numpy-порт против C++')
    sim = PR.PreisachSim(N=40, n_hyst_pr=201, n_newton=4)
    r, nrec = run_window(sim, 3.0, 1.0, 12, 4)
    ref = dict(dTxx=(2.146315411657e-06, 1e-8), P=(9.305875055544e-01, 1e-9), Pdiss=(1.934925909097e-03, 1e-9),
               Psrc=(1.861175e-03, 1e-6), Pnum=(7.392495e-05, 1e-6))
    good = nrec == 8378
    for k, (v, tol) in ref.items():
        d = abs(r[k] - v) / abs(v)
        good &= d < tol
        print(f'   {k:6s} numpy = {r[k]: .12e}  C++ = {v: .12e}  отн. разн. = {d:.2e} (допуск {tol:.0e})')
    print(f'   точек записи = {nrec} (C++: 8378)  [{flag(good)}]')


class CppExact:
    """Построчная копия PreisachEngine::implicit_step_exact / init_exact / M_of (mendrive_core.cpp, FIX-HC)."""

    def __init__(self, al, be, Ms):
        self.al, self.be, self.n, self.w = al, be, al.size, Ms / al.size
        self.ordA = sorted(range(self.n), key=lambda k: al[k]); self.ordB = sorted(range(self.n), key=lambda k: -be[k])
        self.alA = [al[k] for k in self.ordA]; self.beB = [be[k] for k in self.ordB]

    def init(self):
        return [1.0 if a <= 0 else -1.0 for a in self.al]

    def M_of(self, s):
        M = 0.0
        for k in range(self.n):
            M += self.w * s[k]
        return M

    def step(self, s, H_old, rhs, leak):
        a1 = 1 + leak; b = H_old - rhs; c8 = 8 * math.pi * self.w; H = b / a1; acc = 0.0
        if H >= H_old:
            p = bisect.bisect_left(self.alA, H_old)
            while p < self.n:
                k = self.ordA[p]; a = self.al[k]
                if a > H:
                    break
                d = 0.5 * (1 - s[k])
                if d > 0:
                    Fm = a1 * a - b + c8 * acc; Fp = Fm + c8 * d
                    if Fp >= 0:
                        s[k] = s[k] - Fm / (c8 * d) * (1 - s[k]); H = a; break
                    acc += d; s[k] = 1.0; H = (b - c8 * acc) / a1
                p += 1
        else:
            p = 0
            while p < self.n and self.beB[p] > H_old:
                p += 1
            while p < self.n:
                k = self.ordB[p]; bb = self.be[k]
                if bb < H:
                    break
                u = 0.5 * (1 + s[k])
                if u > 0:
                    Fm = a1 * bb - b - c8 * acc; Fp = Fm - c8 * u
                    if Fp <= 0:
                        s[k] = s[k] - Fm / (c8 * u) * (1 + s[k]); H = bb; break
                    acc += u; s[k] = -1.0; H = (b + c8 * acc) / a1
                p += 1
        return H, self.M_of(s)


def test_exact():
    print('--- 4) preisach_solver=exact: невязка, инвариант, C++-копия')
    rng = np.random.default_rng(2)
    al, be = PR.preisach_thresholds(201); nc = 5; leak = 0.02
    fx = PR.PreisachFast(al, be, 1.0, nc); z0 = np.zeros(nc); M = fx.commit(z0, z0); H = z0.copy()
    ce = CppExact(al, be, 1.0); S = [ce.init() for _ in range(nc)]; Hc = H.copy()
    maxF = 0.0; bad = 0; dH = dM = 0.0
    for step in range(2000):
        rhs = -0.08 * np.cos(0.004 * step * np.arange(1, nc + 1)) * (1 + np.arange(nc)) + 0.005 * rng.standard_normal(nc)
        Hn, Mn = fx.implicit_step_exact(H, M, rhs, leak)
        F = Hn - H + PR.FP * (Mn - M) + leak * Hn + rhs
        maxF = max(maxF, float(np.abs(F).max()))
        for c in range(nc):
            if np.any(fx.S[c, fx.al_s < Hn[c]] < 1 - 1e-12) or np.any(fx.S[c, fx.be_in_a > Hn[c]] > -1 + 1e-12):
                bad += 1
            h, m = ce.step(S[c], Hc[c], rhs[c], leak); Hc[c] = h
            dH = max(dH, abs(h - Hn[c])); dM = max(dM, abs(m - Mn[c]))
        bad += int(fx.S.min() < -1 - 1e-12 or fx.S.max() > 1 + 1e-12)
        H, M = Hn, Mn
    print(f'   max|F_res| = {maxF:.1e}, нарушений инварианта: {bad}, C++-копия: max|dH| = {dH:.1e}, max|dM| = {dM:.1e}  '
          f'[{flag(maxF < 1e-12 and bad == 0 and dH < 1e-12 and dM < 1e-12)}]')


def test_nsteps():
    print('--- 5) FIX-HC: число шагов при period_sync')
    T = 2 * math.pi / 3.0; dt = PR.sync_dt(80, 3.0); spp = int(round(T / dt))
    old = int(15 * T / dt); new = int(math.floor(15 * T / dt + 1e-9))
    print(f'   N=80, 15 периодов: spp = {spp}, int(n T/dt) = {old} (= 15 spp - {15 * spp - old}), с допуском = {new}  '
          f'[{flag(new == 15 * spp)}]')


def test_mendrive():
    exe = os.path.join(ROOT, 'mendrive')
    if not os.path.exists(exe):
        print('--- 6) ./mendrive не собран -- пропуск'); return
    print('--- 6) ./mendrive preisach_solver=exact против numpy')
    out = os.path.join(HERE, 'out_hyst_exact')
    cmd = [exe, 'N=40', 'ferrite_model=Preisach', 'excitation_mode=magnetic_right', 'n_hyst_pr=201', 'n_newton=4',
           'omega0=3', 'n_periods_total=12', 'record_from_period=4', 'amp=5', 'ramp_periods=2.0', 'last_frac=0.5',
           'ts_every=0', 'fft_bins=0', 'sigma_m_leak_pr=3.0', 'sigma_e_left=3.0', 'preisach_solver=exact', f'out_dir={out}']
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-2000:]); flag(False); return
    s = {}
    for l in open(os.path.join(out, 'summary.txt'), encoding='utf-8'):
        if '=' in l and not l.startswith('#'):
            k, v = l.strip().split('=', 1)
            try: s[k] = float(v)
            except ValueError: pass
    sim = PR.PreisachSim(N=40, n_hyst_pr=201, n_newton=4, solver='exact')
    ref, _ = run_window(sim, 3.0, 5.0, 12, 4)
    d1 = abs(s['P_src_avg'] - ref['Psrc']) / abs(ref['Psrc']); d2 = abs(s['Pdiss_H_dMdt'] - ref['Pmag']) / abs(ref['Pmag'])
    d3 = abs(s['P_num_residual']) / abs(s['P_src_avg'])
    print(f'   P_src: C++ {s["P_src_avg"]:.10e} numpy {ref["Psrc"]:.10e} ({d1:.1e}); H dM/dt: C++ {s["Pdiss_H_dMdt"]:.10e} '
          f'numpy {ref["Pmag"]:.10e} ({d2:.1e}); |P_num|/P_src = {d3:.1e}  [{flag(d1 < 1e-7 and d2 < 1e-7 and d3 < 1e-12)}]')


# ----------------------------------------------------------------------------------------------------------
# FIX-HC2: Preisach2D
# ----------------------------------------------------------------------------------------------------------
class Cpp2D:
    """Построчная копия PreisachEngine2D (mendrive_core.cpp): конструктор, count_up, first_dn, eval_rows, eval_bits,
    implicit_step (cpp; FIX-HC2: 0/0 -> 0), init_exact, M_exact, exact_core, implicit_step_exact (rows, bits),
    bits_to_rows, rows_to_bits, M_exact_bits. long double -> double. bits: список bool длины n_grid^2 (k = i*n + j)."""

    def __init__(self, Ms=1.0, Hc_mean=1.0, Hc_sigma=0.3, Hb_sigma=0.5, n_grid=21):
        n = n_grid; self.n = n
        hc_lo = max(0.0, Hc_mean - 4 * Hc_sigma); hc_hi = Hc_mean + 4 * Hc_sigma
        self.hi_lo = -4 * Hb_sigma; hi_hi = 4 * Hb_sigma
        self.hc, self.hi = [], []
        for i in range(n):
            f = i / (n - 1) if n > 1 else 0.0
            self.hc.append(hc_lo + (hc_hi - hc_lo) * f); self.hi.append(self.hi_lo + (hi_hi - self.hi_lo) * f)
        self.dhi = (hi_hi - self.hi_lo) / (n - 1) if n > 1 else 0.0

        def gauss(x, mu, sg):
            z = (x - mu) / sg
            return math.exp((-0.5) * z * z)
        self.w_hc = [gauss(x, Hc_mean, Hc_sigma) for x in self.hc]; self.w_hi = [gauss(x, 0.0, Hb_sigma) for x in self.hi]
        wsum = 0.0
        for i in range(n):
            for j in range(n):
                wsum += self.w_hc[i] * self.w_hi[j]
        self.scale = Ms / wsum
        self.S_hi = [0.0]
        for j in range(n):
            self.S_hi.append(self.S_hi[j] + self.w_hi[j])
        self.S_tot = self.S_hi[n]

    def count_up(self, i, H):
        hc, n, g = self.hc[i], self.n, 0
        if self.dhi > 0:
            x = (H - hc - self.hi_lo) / self.dhi
            if not (x > -1): g = 0
            elif x >= n: g = n
            else: g = int(math.floor(x)) + 1
            g = max(0, min(n, g))
        while g < n and H >= self.hi[g] + hc: g += 1
        while g > 0 and not (H >= self.hi[g - 1] + hc): g -= 1
        return g

    def first_dn(self, i, H):
        hc, n, g = self.hc[i], self.n, self.n
        if self.dhi > 0:
            x = (H + hc - self.hi_lo) / self.dhi
            if not (x > 0): g = 0
            elif x >= n: g = n
            else: g = int(math.ceil(x))
            g = max(0, min(n, g))
        while g > 0 and H <= self.hi[g - 1] - hc: g -= 1
        while g < n and not (H <= self.hi[g] - hc): g += 1
        return g

    def eval_rows(self, K, H_old, H_new, commit):
        rising = H_new >= H_old; acc = 0.0
        for i in range(self.n):
            k = K[i]
            kn = max(k, self.count_up(i, H_new)) if rising else min(k, self.first_dn(i, H_new))
            if commit: K[i] = kn
            acc += self.w_hc[i] * (2 * self.S_hi[kn] - self.S_tot)
        return acc * self.scale

    def eval_bits(self, st, H_old, H_new, commit):
        rising = H_new >= H_old; M = 0.0; k = 0
        for i in range(self.n):
            hc, wh = self.hc[i], self.w_hc[i]
            for j in range(self.n):
                s = st[k]; hi = self.hi[j]; alpha, beta = hi + hc, hi - hc
                if rising:
                    if H_new >= alpha: s = True
                else:
                    if H_new <= beta: s = False
                if commit: st[k] = s
                w = wh * self.w_hi[j]; w = w * self.scale
                M += w * (1 if s else -1)
                k += 1
        return M

    def implicit_step(self, ev, st, H_old, M_old, rhs, leak, n_iter):
        H_new = H_old - rhs; tol = 1e-10
        for _ in range(n_iter):
            M_new = ev(st, H_old, H_new, False)
            F = H_new - H_old + FP * (M_new - M_old) + leak * H_new + rhs
            den = H_new - H_old + 1e-15
            if den != 0: dM = (M_new - M_old) / den
            else: dM = 0.0 if M_new == M_old else math.inf          # IEEE: x/0 = inf; FIX-HC2: 0/0 -> 0
            delta = F / (1.0 + FP * dM + leak)
            H_new -= 0.5 * delta
            if abs(delta) < tol: break
        M_new = ev(st, H_old, H_new, True)
        return H_new, M_new

    # ---- FIX-HC2: exact ----
    def init_exact(self, K, fr):
        for i in range(self.n): K[i] = self.count_up(i, 0.0); fr[i] = 0.0

    def M_exact(self, K, fr):
        acc = 0.0
        for i in range(self.n):
            k = K[i]; s = self.S_hi[k]
            if k < self.n and fr[i] != 0.0: s += fr[i] * self.w_hi[k]
            acc += self.w_hc[i] * (2 * s - self.S_tot)
        return acc * self.scale

    def exact_core(self, K, fr, H_old, rhs, leak):
        a1 = 1.0 + leak; b = H_old - rhs; c8 = 8 * math.pi * self.scale
        H = b / a1; rising = H >= H_old; cand = []
        for i in range(self.n):
            if rising:
                cu = self.count_up(i, H)
                for j in range(K[i], cu):
                    d = 1.0 - fr[i] if j == K[i] else 1.0
                    if not (d > 0): continue
                    cand.append((self.hi[j] + self.hc[i], c8 * (self.w_hc[i] * self.w_hi[j]) * d, d, i, j))
            else:
                fd = self.first_dn(i, H); top = K[i] if fr[i] > 0 else K[i] - 1
                for j in range(top, fd - 1, -1):
                    u = fr[i] if j == K[i] else 1.0
                    if not (u > 0): continue
                    cand.append((self.hi[j] - self.hc[i], c8 * (self.w_hc[i] * self.w_hi[j]) * u, u, i, j))
        cand.sort(key=(lambda c: (c[0], c[3])) if rising else (lambda c: (-c[0], c[3])))
        acc = 0.0
        for thr, dF, dd, i, j in cand:
            if rising:
                if thr > H: break
                Fm = a1 * thr - b + acc; Fp = Fm + dF
                if Fp >= 0:
                    f = min(1.0, max(0.0, -Fm / dF)); fn = fr[i] + f * dd
                    if fn >= 1: K[i] = j + 1; fr[i] = 0.0
                    else: K[i] = j; fr[i] = fn
                    H = thr; break
                acc += dF; K[i] = j + 1; fr[i] = 0.0; H = (b - acc) / a1
            else:
                if thr < H: break
                Fm = a1 * thr - b - acc; Fp = Fm - dF
                if Fp <= 0:
                    f = min(1.0, max(0.0, Fm / dF)); fn = dd * (1.0 - f)
                    if fn >= 1: K[i] = j + 1; fr[i] = 0.0
                    else: K[i] = j; fr[i] = fn
                    H = thr; break
                acc += dF; K[i] = j; fr[i] = 0.0; H = (b + acc) / a1
        return H

    def step_exact_rows(self, K, fr, H_old, rhs, leak):
        H = self.exact_core(K, fr, H_old, rhs, leak)
        return H, self.M_exact(K, fr)

    def bits_to_rows(self, st):
        K = []
        for i in range(self.n):
            g = 0
            while g < self.n and st[i * self.n + g]: g += 1
            K.append(g)
        return K

    def rows_to_bits(self, K, st):
        for i in range(self.n):
            for j in range(self.n): st[i * self.n + j] = j < K[i]

    def M_exact_bits(self, st, fr):
        M = 0.0; k = 0
        for i in range(self.n):
            wh = self.w_hc[i]; first_off = True
            for j in range(self.n):
                s = 1.0 if st[k] else -1.0
                if s < 0 and first_off:
                    first_off = False
                    if fr[i] != 0.0: s = 2.0 * fr[i] - 1.0
                w = wh * self.w_hi[j]; w = w * self.scale
                M += w * s; k += 1
        return M

    def init_exact_bits(self, st, fr):
        K = [0] * self.n; self.init_exact(K, fr); self.rows_to_bits(K, st)

    def step_exact_bits(self, st, fr, H_old, rhs, leak):
        K = self.bits_to_rows(st)
        H = self.exact_core(K, fr, H_old, rhs, leak)
        self.rows_to_bits(K, st)
        return H, self.M_exact_bits(st, fr)


def _drive(step, nc):
    """Тестовый «привод»: rhs_c(t) -- синусоиды разных частот и амплитуд + шум (H проходит всю сетку порогов)."""
    k = np.arange(nc)
    return -0.05 * (1 + 0.6 * k) * np.cos(0.004 * step * (1 + 0.35 * k)) + 0.004 * np.sin(1.7 * step + k)


def test_p2d_copy():
    print('--- 7а) Preisach2D: Python-копия C++ (rows, bits) против numpy (cpp и exact)')
    ng, nc, leak, nst = 13, 4, 0.02, 1200
    cp = Cpp2D(n_grid=ng)
    for solver in ('cpp', 'exact'):
        fx = PR.Preisach2DFast(1.0, 1.0, 0.3, 0.5, ng, nc)
        Kr = [[0] * ng for _ in range(nc)]; Fr = [[0.0] * ng for _ in range(nc)]
        Sb = [[False] * (ng * ng) for _ in range(nc)]; Fb = [[0.0] * ng for _ in range(nc)]
        H = np.zeros(nc)
        if solver == 'exact':
            M = fx.init_exact()
            for c in range(nc):
                cp.init_exact(Kr[c], Fr[c]); cp.init_exact_bits(Sb[c], Fb[c])
            Mr = [cp.M_exact(Kr[c], Fr[c]) for c in range(nc)]; Mb = [cp.M_exact_bits(Sb[c], Fb[c]) for c in range(nc)]
        else:
            M = np.full(nc, -1.0); Mr = [-1.0] * nc; Mb = [-1.0] * nc
        dH = dM = dMb = maxF = 0.0; same = True; bad = 0; npart = 0
        for st in range(nst):
            rhs = _drive(st, nc)
            if solver == 'exact':
                Hn, Mn = fx.implicit_step_exact(H, M, rhs, leak)
            else:
                Hn, Mn = fx.implicit_step(H, M, rhs, leak, 8)
            for c in range(nc):
                if solver == 'exact':
                    h, m = cp.step_exact_rows(Kr[c], Fr[c], H[c], rhs[c], leak)
                    hb, mb = cp.step_exact_bits(Sb[c], Fb[c], H[c], rhs[c], leak)
                else:
                    h, m = cp.implicit_step(cp.eval_rows, Kr[c], H[c], Mr[c], rhs[c], leak, 8)
                    hb, mb = cp.implicit_step(cp.eval_bits, Sb[c], H[c], Mb[c], rhs[c], leak, 8)
                dH = max(dH, abs(h - Hn[c]), abs(hb - Hn[c])); dM = max(dM, abs(m - Mn[c])); dMb = max(dMb, abs(mb - Mn[c]))
                same &= (list(fx.K[c]) == Kr[c]) and (cp.bits_to_rows(Sb[c]) == Kr[c])
                same &= bool(np.allclose(fx.fr[c], Fr[c], rtol=0, atol=1e-12) and np.allclose(Fb[c], Fr[c], rtol=0, atol=1e-12))
                Mr[c], Mb[c] = m, mb
            if solver == 'exact':
                F = Hn - H + PR.FP * (Mn - M) + leak * Hn + rhs
                maxF = max(maxF, float(np.abs(F).max()))
                npart += int((fx.fr > 0).sum())
                for c in range(nc):   # инвариант: alpha < H -> включены, beta > H -> выключены, 0 <= fr < 1
                    lowA = np.sum(fx.A < Hn[c], axis=1); hiB = np.sum(fx.B <= Hn[c], axis=1)
                    bad += int(np.any(lowA > fx.K[c]) or np.any(hiB < fx.K[c] + (fx.fr[c] > 0))
                               or fx.fr[c].min() < 0 or fx.fr[c].max() >= 1)
            H, M = Hn, Mn
        extra = (f', max|F_res| = {maxF:.1e}, нарушений инварианта: {bad}, дробных реле (сумма по шагам): {npart}'
                 if solver == 'exact' else '')
        good = same and dH < 1e-12 and dM < 1e-12 and dMb < 1e-12 and (solver == 'cpp' or (maxF < 1e-12 and bad == 0 and npart > 0))
        print(f'   {solver:5s}: n_grid={ng}, {nc} ячейки, {nst} шагов: состояния (numpy = rows-копия = bits-копия): {same}, '
              f'max|dH| = {dH:.1e}, max|dM| rows = {dM:.1e}, bits = {dMb:.1e}{extra}  [{flag(good)}]')


def test_p2d_exact():
    print('--- 7б) Preisach2D в FDTD: exact против cpp (N=40, n_grid=21, 12 периодов, запись с 4-го)')
    for amp in (5.0, 30.0):
        rr = {}
        for sv in ('exact', 'cpp'):
            sim = PR.PreisachSim(N=40, model='Preisach2D', n_grid=21, n_newton=20, solver=sv)
            rr[sv], _ = run_window(sim, 3.0, amp, 12, 4)
        e, c = rr['exact'], rr['cpp']
        be = (e['Psrc'] - e['Pdiss']) / e['Psrc']; bc = (c['Psrc'] + c['Pnum'] - c['Pdiss']) / c['Psrc']
        good = abs(e['Pnum']) < 1e-12 * e['Psrc'] and abs(be) < 3e-4 and abs(bc) < 3e-4 and c['Pnum'] / c['Pmag'] > 0.5
        print(f'   amp={amp:g}: exact P_src={e["Psrc"]:.6e} P_num/P_src={e["Pnum"] / e["Psrc"]:.1e} '
              f'(P_src-P_diss)/P_src={be:.1e} гист.доля={e["Pmag"] / e["Psrc"]:.4f} | cpp(nn=20) P_num/P_HdM={c["Pnum"] / c["Pmag"]:.3f} '
              f'P_num/P_src={c["Pnum"] / c["Psrc"]:.4f} (P_src+P_num-P_diss)/P_src={bc:.1e}  [{flag(good)}]')


P2D_LOG3 = dict(dTxx=(5.351497660172e-05, 1e-8), P=(2.326832448817e+01, 1e-9), Pdiss=(4.856624483200e-02, 1e-9),
                Psrc=(4.653665e-02, 1e-6), Pnum=(2.033752e-03, 1e-6))


def test_p2d_default():
    print('--- 7в) Preisach2D cpp по умолчанию -- прежний')
    sim = PR.PreisachSim(N=40, model='Preisach2D', n_grid=21, n_newton=4)
    r, nrec = run_window(sim, 3.0, 5.0, 12, 4)
    good = nrec == 8378
    for k, (v, tol) in P2D_LOG3.items():
        dd = abs(r[k] - v) / abs(v); good &= dd < tol
        print(f'   {k:6s} numpy = {r[k]: .12e}  C++ (log_3) = {v: .12e}  отн. разн. = {dd:.2e} (допуск {tol:.0e})')
    print(f'   numpy-порт cpp воспроизводит make test (Preisach2D_rows/bits)  [{flag(good)}]')
    bk = os.path.join(ROOT, 'backup_before_p2d_exact', 'mendrive_core.cpp')
    if not os.path.exists(bk):
        print('   backup_before_p2d_exact/mendrive_core.cpp нет -- текстовая проверка пропущена'); return
    import difflib
    a = open(bk, encoding='utf-8').read().split('\n'); b = open(os.path.join(ROOT, 'mendrive_core.cpp'), encoding='utf-8').read().split('\n')
    rem = [l for l in difflib.unified_diff(a, b, lineterm='', n=0) if l.startswith('-') and not l.startswith('---')]
    allowed = all('PR2D_BITS) return (double)n_fer' in l or 'return (double)n_fer * 4.0 * pr2d->n_grid;' in l for l in rem)
    print(f'   mendrive_core.cpp против backup_before_p2d_exact/: удалено строк {len(rem)} (только state_bytes: {allowed})  '
          f'[{flag(allowed)}]')


def test_p2d_mendrive():
    exe = os.path.join(ROOT, 'mendrive')
    if not os.path.exists(exe):
        print('--- 8) ./mendrive не собран -- пропуск'); return
    print('--- 8) ./mendrive Preisach2D: cpp (= make test) и exact (против numpy)')

    def run(algo, solver, amp, tag):
        out = os.path.join(HERE, f'out_p2d_{tag}')
        cmd = [exe, 'N=40', 'ferrite_model=Preisach2D', 'excitation_mode=magnetic_right', 'n_grid=21', 'n_newton=4',
               'omega0=3', 'n_periods_total=12', 'record_from_period=4', f'amp={amp}', 'ramp_periods=2.0', 'last_frac=0.5',
               'ts_every=0', 'fft_bins=0', 'sigma_m_leak_pr=3.0', 'sigma_e_left=3.0', f'pr2d_algo={algo}',
               f'preisach_solver={solver}', 'threads=1', f'out_dir={out}']
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            print(r.stdout[-2000:], r.stderr[-2000:]); return None
        s = {}
        for l in open(os.path.join(out, 'summary.txt'), encoding='utf-8'):
            if '=' in l and not l.startswith('#'):
                k, v = l.strip().split('=', 1)
                try: s[k] = float(v)
                except ValueError: pass
        return s
    sim = PR.PreisachSim(N=40, model='Preisach2D', n_grid=21, n_newton=4, solver='exact')
    ref, _ = run_window(sim, 3.0, 5.0, 12, 4)
    for algo in ('rows', 'bits'):
        s = run(algo, 'cpp', 5.0, algo + '_cpp')
        if s is None: flag(False); continue
        d1 = abs(s['Pdiss_avg'] - P2D_LOG3['Pdiss'][0]) / P2D_LOG3['Pdiss'][0]
        d2 = abs(s['P_avg'] - P2D_LOG3['P'][0]) / P2D_LOG3['P'][0]
        print(f'   {algo} cpp: Pdiss_avg {s["Pdiss_avg"]:.12e} ({d1:.1e}), P_avg {s["P_avg"]:.12e} ({d2:.1e})  [{flag(d1 < 1e-9 and d2 < 1e-9)}]')
        s = run(algo, 'exact', 5.0, algo + '_exact')
        if s is None: flag(False); continue
        d3 = abs(s['P_src_avg'] - ref['Psrc']) / abs(ref['Psrc']); d4 = abs(s['P_num_residual']) / abs(s['P_src_avg'])
        print(f'   {algo} exact: P_src C++ {s["P_src_avg"]:.10e} numpy {ref["Psrc"]:.10e} ({d3:.1e}); |P_num|/P_src = {d4:.1e}  '
              f'[{flag(d3 < 1e-7 and d4 < 1e-12)}]')


if __name__ == '__main__':
    test_rng(); test_fast_vs_naive(); test_regression(); test_exact(); test_nsteps(); test_mendrive()
    test_p2d_copy(); test_p2d_exact(); test_p2d_default(); test_p2d_mendrive()
    print('\nИТОГ test_hyst_check:', 'OK' if OK else 'FAIL')
    sys.exit(0 if OK else 1)
