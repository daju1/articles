# -*- coding: utf-8 -*-
"""
fdtd1d_ref.py -- построчная numpy-копия ЛИНЕЙНОЙ части шага MenDriveSim::step_once (standalone/mendrive_core.cpp,
пометки // MODE:) и накопления гармоник main.cpp (// FIELDS:). Нужна, чтобы проверять схему, знаки источников,
конвенцию фазы и нормировку БЕЗ компилятора, а после сборки -- сравнивать с ./mendrive бит-в-бит (до ~1e-12).

Поддерживаются: все excitation_mode (legacy и новые), polarization TE/TM/both, феррит 'Linear'
(mu_yy_lin, mu_zz_lin, sigma_m_leak) и 'none'-подобный (mu=1), eps_left/eps_ferrite, src_k_phase, src_sigma_fix.
Нелинейные модели (JA/LLG/Preisach) здесь НЕ эмулируются (для них есть tests/compare_ctypes.py); Preisach 1D --
в preisach_ref.py (наследник FDTD1D, README §14).
"""
import math

import numpy as np

from linear1d import EXCITATIONS, polarization_of


class FDTD1D:
    def __init__(self, N=160, a=0.2, h_l=0.2, h_r=0.2, dt_frac=0.1, excitation_mode='jm_z_right',
                 polarization='auto', sigma_e_left=3.0, sigma_e_ferrite=0.0, eps_left=1.0, eps_ferrite=1.0,
                 mu_yy_lin=1.0, mu_zz_lin=1.0, sigma_m_leak=0.0, skin_depth=0.06, src_k_phase=0.0,
                 src_sigma_fix=0, waveform=None, pulse=None, ramp_shape='linear', dt_override=0.0):
        self.N = N; self.a = a
        self.ramp_shape = ramp_shape   # RAMP: 'linear' (как раньше) | 'cos2' (гладкое включение sin^2)
        x_min, x_max = -(a + h_l), (a + h_r)
        self.dx = (x_max - x_min) / N; self.dt = dt_frac * self.dx
        self.dt_synced = dt_override > 0   # FIX-HC: число шагов n*spp без усечения (как n_steps_sync в main.cpp)
        if dt_override > 0:            # SYNC: dt = T/spp (period_sync=1 в main.cpp)
            self.dt = dt_override
        dx, dt = self.dx, self.dt
        self.xA = x_min + dx * np.arange(N + 1); self.xB = x_min + dx * (np.arange(N) + 0.5)
        leftA, rightA = self.xA < -a, self.xA > a
        leftB, rightB = self.xB < -a, self.xB > a
        self.rightB = rightB
        self.leftA, self.rightA, self.leftB = leftA, rightA, leftB   # GAP
        # WAVE/PULSE: waveform -- объект Waveform (None = sin), pulse = dict(on=, off=, cycles=, edge=)
        self.wave = waveform if (waveform is not None and not waveform.is_plain_sine()) else None
        self.pulse = pulse if (pulse and pulse.get('cycles', 0) > 0) else None
        self.wave_obj = waveform if waveform is not None else Waveform()
        kind, comp, side = EXCITATIONS[excitation_mode]
        self.kind, self.comp, self.side = kind, comp, side
        pol = polarization_of(excitation_mode) if polarization == 'auto' else polarization
        self.upd_TE = pol in ('TE', 'both'); self.upd_TM = pol in ('TM', 'both')
        sig = np.where(leftA, sigma_e_left, np.where(rightA, sigma_e_ferrite, 0.0))
        eps = np.where(leftA, eps_left, np.where(rightA, eps_ferrite, 1.0))
        self.eps_A = eps   # USERFORCE
        self.Ca_e = (eps - 2 * math.pi * sig * dt) / (eps + 2 * math.pi * sig * dt)
        self.Cb_e = (dt / dx) / (eps + 2 * math.pi * sig * dt)
        # FIX: при src_sigma_fix=0 Cj_e был скаляром, а ниже берётся срез Cj_e[1:N] (TypeError)
        self.Cj_e = dt * 4 * math.pi / ((eps + 2 * math.pi * sig * dt) if src_sigma_fix else np.ones(N + 1))
        # магнитные коэффициенты (феррит 'Linear'); вне феррита mu=1, sigma_m=0
        mu_y = np.where(rightB, mu_yy_lin, 1.0); mu_z = np.where(rightB, mu_zz_lin, 1.0)
        sm = np.where(rightB, sigma_m_leak, 0.0)
        self.mu_yB, self.mu_zB = mu_y, mu_z   # USERFORCE: B = mu H
        self.Ca_hy = (mu_y - 2 * math.pi * sm * dt) / (mu_y + 2 * math.pi * sm * dt)
        self.Cb_hy = dt / (mu_y + 2 * math.pi * sm * dt)
        self.Ca_hz = (mu_z - 2 * math.pi * sm * dt) / (mu_z + 2 * math.pi * sm * dt)
        self.Cb_hz = dt / (mu_z + 2 * math.pi * sm * dt)
        # источник: огибающая exp(-xi/delta), фаза k*xi (xi -- глубина в стенке)
        on_A = (kind == 'e'); xg = self.xA if on_A else self.xB
        inwall = (xg > a) if side == 'right' else (xg < -a)
        xi = (xg - a) if side == 'right' else (-a - xg)
        env = np.where(inwall, np.exp(-xi / skin_depth), 0.0)
        self.src_c = env * np.cos(src_k_phase * xi); self.src_s = env * np.sin(src_k_phase * xi)
        self.k_phase = src_k_phase
        self.Ey = np.zeros(N + 1); self.Ez = np.zeros(N + 1); self.Hy = np.zeros(N); self.Hz = np.zeros(N)
        self.Hy_prev = np.zeros(N); self.Hz_prev = np.zeros(N)
        self.Ey_prev = np.zeros(N + 1); self.Ez_prev = np.zeros(N + 1)   # USERFORCE: E^n после шага
        self.j = np.zeros(N + 1 if on_A else N)
        self.t = 0.0

    def step(self, omega0, amp, ramp_periods, T):
        dt, dx, N = self.dt, self.dx, self.N
        ramp = min(1.0, self.t / (ramp_periods * T))
        if self.ramp_shape == 'cos2':   # RAMP: S(x) = sin^2(pi x/2) = (1 - cos(pi x))/2
            ramp = smooth_step(self.t / (ramp_periods * T))
        custom = (self.wave is not None) or (self.pulse is not None)   # WAVE/PULSE (как wf_custom в C++)
        if custom and self.pulse is not None:
            ramp = pulse_envelope(self.t, T, **self.pulse)
        if self.k_phase == 0.0:
            s = amp * ramp * (self.wave_obj(omega0 * self.t) if custom else math.sin(omega0 * self.t))
            self.j = s * self.src_c
        else:
            sa = amp * ramp
            self.j = sa * (math.sin(omega0 * self.t) * self.src_c - math.cos(omega0 * self.t) * self.src_s)
        je_y = self.j if (self.kind, self.comp) == ('e', 'y') else 0.0
        je_z = self.j if (self.kind, self.comp) == ('e', 'z') else 0.0
        jm_y = self.j if (self.kind, self.comp) == ('m', 'y') else 0.0
        jm_z = self.j if (self.kind, self.comp) == ('m', 'z') else 0.0
        if self.upd_TE:
            self.Ey_prev = self.Ey
            Ey_new = np.zeros(N + 1)
            Ey_new[1:N] = (self.Ca_e[1:N] * self.Ey[1:N] - self.Cb_e[1:N] * (self.Hz[1:] - self.Hz[:-1])
                           - self.Cj_e[1:N] * (je_y[1:N] if np.ndim(je_y) else 0.0))
            self.Ey = Ey_new
        if self.upd_TM:
            self.Ez_prev = self.Ez
            Ez_new = np.zeros(N + 1)
            Ez_new[1:N] = (self.Ca_e[1:N] * self.Ez[1:N] + self.Cb_e[1:N] * (self.Hy[1:] - self.Hy[:-1])
                           - self.Cj_e[1:N] * (je_z[1:N] if np.ndim(je_z) else 0.0))
            self.Ez = Ez_new
        if self.upd_TE:
            rotE_z = (self.Ey[1:] - self.Ey[:-1]) / dx
            self.Hz_prev = self.Hz
            self.Hz = self.Ca_hz * self.Hz - self.Cb_hz * (rotE_z + 4 * math.pi * jm_z)
        if self.upd_TM:
            rotE_y = (self.Ez[1:] - self.Ez[:-1]) / dx
            self.Hy_prev = self.Hy
            self.Hy = self.Ca_hy * self.Hy + self.Cb_hy * (rotE_y - 4 * math.pi * jm_y)
        self.t += dt


def run_harmonics(sim, omega0, n_periods_total, harm_periods, amp=1.0, ramp_periods=2.0, harmonics=(1,),
                  time_convention='minus'):
    """
    Прогон + накопление гармоник на лету (как // FIELDS: в main.cpp):
        F~_n(x) = (c_n / T_rec) * sum_k F(x, tau_k) * exp(+s*i*n*omega*tau_k) * dt,   c_0 = 1, c_n = 2,
    s = +1 для time_convention='minus' (F = Re[F~ e^{-i w t}], как в ноутбуках), s = -1 для 'plus'.
    tau_k -- истинное время отсчёта: E в t, H в t + dt/2 (схема Йи), j в t - dt.
    Возвращает dict {n: {'Ey','Ez','Hy','Hz','j'}} на A-сетке (H интерполируется в узлы xA).
    """
    T = 2 * math.pi / omega0; dt = sim.dt
    nsteps = int(n_periods_total * T / dt)
    spp = max(1, int(round(T / dt)))
    n_acc = harm_periods * spp
    start = nsteps - n_acc
    s = 1.0 if time_convention == 'minus' else -1.0
    acc = {n: {k: 0j for k in ()} for n in harmonics}
    for n in harmonics:
        acc[n] = dict(Ey=np.zeros(sim.N + 1, complex), Ez=np.zeros(sim.N + 1, complex),
                      Hy=np.zeros(sim.N, complex), Hz=np.zeros(sim.N, complex), j=np.zeros(sim.j.size, complex))
    for step in range(nsteps):
        sim.step(omega0, amp, ramp_periods, T)
        if step >= start:
            t = sim.t
            for n in harmonics:
                zE = np.exp(1j * s * n * omega0 * t)
                zH = np.exp(1j * s * n * omega0 * (t + 0.5 * dt))
                zj = np.exp(1j * s * n * omega0 * (t - dt))
                A = acc[n]
                A['Ey'] += sim.Ey * zE; A['Ez'] += sim.Ez * zE
                A['Hy'] += sim.Hy * zH; A['Hz'] += sim.Hz * zH
                A['j'] += sim.j * zj
    T_rec = n_acc * dt
    out = {}
    for n in harmonics:
        c = (1.0 if n == 0 else 2.0) * dt / T_rec
        A = acc[n]
        res = {k: c * v for k, v in A.items()}
        for k in ('Hy', 'Hz'):
            h = res[k]; hA = np.empty(sim.N + 1, complex)
            hA[1:sim.N] = 0.5 * (h[1:] + h[:-1]); hA[0] = h[0]; hA[sim.N] = h[-1]
            res[k + '_A'] = hA
        out[n] = res
    return out


# ============================================================================
# WAVE/PULSE: numpy-эквивалент MenDriveSim::src_wave_raw / src_wave / pulse_envelope (README §12.3--12.4)
# ============================================================================
def smooth_step(x):
    """Гладкая ступенька 0 -> 1 на [0, 1] (приподнятый косинус), S(x) + S(1 - x) = 1."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    return 0.5 - 0.5 * math.cos(math.pi * x)


class Waveform:
    """w(phi) = scale * raw(u), u = phi/(2 pi) mod 1; при обращении времени u -> (-u) mod 1."""

    NAMES = ('sine', 'saw', 'saw_rev', 'square_asym', 'harm2')

    def __init__(self, waveform='sine', norm='rms', edge=0.05, duty=0.5, time_reverse=0, h2=0.5,
                 h2_phase=0.7853981633974483):
        if waveform not in self.NAMES:
            raise ValueError('waveform: ' + waveform)
        self.waveform, self.norm, self.edge, self.duty = waveform, norm, float(edge), float(duty)
        self.time_reverse, self.h2, self.h2_phase = int(time_reverse), float(h2), float(h2_phase)
        self.scale = 1.0
        self.rms, self.peak, self.mean = 1 / math.sqrt(2), 1.0, 0.0
        if waveform != 'sine':
            M = 1 << 16
            w = np.array([self.raw((k + 0.5) / M) for k in range(M)])
            rms, peak = math.sqrt(float(np.sum(w * w)) / M), float(np.max(np.abs(w)))
            self.scale = 1 / peak if norm == 'peak' else (1 / math.sqrt(2)) / rms
            self.rms, self.peak, self.mean = self.scale * rms, self.scale * peak, self.scale * float(np.sum(w)) / M

    def is_plain_sine(self):
        return self.waveform == 'sine' and not self.time_reverse

    def raw(self, u):
        e = self.edge
        if self.waveform in ('saw', 'saw_rev'):
            uc = u - math.floor(u + 0.5)
            hh = 0.5 - 0.5 * e
            if not (e > 0) or abs(uc) <= hh:
                return 2 * uc
            v = (uc - 0.5) / (0.5 * e) if uc > 0 else (uc + 0.5) / (0.5 * e)
            return (e - 1.5) * v + 0.5 * v ** 3
        if self.waveform == 'square_asym':
            d = self.duty; A, B = 1 - d, d
            u0 = u - math.floor(u + 0.5)
            u1 = (u - d) - math.floor(u - d + 0.5)
            if e > 0 and abs(u0) < 0.5 * e:
                on = smooth_step((u0 + 0.5 * e) / e)
            elif e > 0 and abs(u1) < 0.5 * e:
                on = 1 - smooth_step((u1 + 0.5 * e) / e)
            else:
                on = 1.0 if u < d else 0.0
            return -B + (A + B) * on
        if self.waveform == 'harm2':
            return math.sin(2 * math.pi * u) + self.h2 * math.sin(4 * math.pi * u + self.h2_phase)
        return math.sin(2 * math.pi * u)

    def __call__(self, phi):
        u = phi / (2 * math.pi); u -= math.floor(u)
        if bool(self.time_reverse) != (self.waveform == 'saw_rev'):
            u = -u; u -= math.floor(u)
        return self.scale * self.raw(u)


def pulse_envelope(t, T, on, off, cycles, edge=1.0):
    """PULSE: огибающая цикла накачка (on периодов) -> пауза (off периодов), cycles циклов."""
    Ton, Tc = on * T, (on + off) * T
    c = math.floor(t / Tc)
    if c < 0 or c >= cycles:
        return 0.0
    tau = t - c * Tc
    if tau >= Ton:
        return 0.0
    Te = min(edge * T, 0.5 * Ton)
    return smooth_step(tau / Te) * smooth_step((Ton - tau) / Te)


# ============================================================================
# GAP: точное дискретное тождество импульса в вакуумном зазоре (README §12.2).
#
# Вакуумная часть схемы Йи (c = 1, lam = dt/dx), TE:
#   E_i^{n+1}       = E_i^n       - lam (H_{i+1/2}^{n+1/2} - H_{i-1/2}^{n+1/2})          (1)
#   H_{i+1/2}^{n+3/2} = H_{i+1/2}^{n+1/2} - lam (E_{i+1}^{n+1} - E_i^{n+1})              (2)
# Билинейная форма по ВСЕМ парам соседних узлов E-H зазора с весом 1/2
#   B(E, H) = sum_{k=iL}^{iR-1} H_{k+1/2} (E_k + E_{k+1}) / 2,   G^n = dx/(4 pi) B(E^n, H^{n+1/2}).
# Тогда G^{n+1} - G^n = [B(E',H'') - B(E',H')] + [B(E',H') - B(E,H')], где каждое слагаемое
# телескопируется: sum (a_i - a_{i-1})(a_i + a_{i-1})/2 = (a_last^2 - a_first^2)/2. Получаем ТОЧНО
#   G^{n+1} - G^n = -dt [T^Y_iR - T^Y_iL],
#   T^Y_i = [ (E_i^{n+1})^2 + H_{i-1/2}^{n+1/2} H_{i+1/2}^{n+1/2} ] / (8 pi)
# (TM: g = -Ez Hy/(4 pi), те же T^Y с (Ez, Hy)). Условия: узлы E [iL, iR] и H [iL, iR-1] -- вакуум.
# Старый Txx_at берёт ((H_{i-1/2}^{n+3/2} + H_{i+1/2}^{n+3/2})/2)^2: другой момент времени (+dt) и
# среднее арифметическое вместо произведения: разность -(H_{i+1/2} - H_{i-1/2})^2/(32 pi) = O(dx^2).
# ============================================================================
def n_steps(sim, n_periods, T):
    """FIX-HC: int(n*T/dt), а при period_sync (dt_override) -- floor(n*T/dt + 1e-9): без потери шага из-за округления."""
    x = n_periods * T / sim.dt
    return int(math.floor(x + 1e-9)) if getattr(sim, 'dt_synced', False) else int(x)


def gap_nodes(sim):
    """Узлы (iL_A, iR_A) -- ближайшие к -a, +a (как в C++), и (iL, iR) после сдвига внутрь до вакуума."""
    a, xA, N = sim.a, sim.xA, sim.N
    iLA = int(np.argmin(np.abs(xA + a))); iRA = int(np.argmin(np.abs(xA - a)))
    srcA = sim.src_c if sim.kind == 'e' else np.zeros(N + 1)

    def vacE(i):
        return (1 <= i <= N - 1 and not sim.leftA[i] and not sim.rightA[i] and sim.Ca_e[i] == 1.0
                and srcA[i] == 0.0)
    iL, iR = iLA, iRA
    while iL < iR and not vacE(iL):
        iL += 1
    while iR > iL and not vacE(iR):
        iR -= 1
    return iLA, iRA, iL, iR


def gap_momentum(sim, iL, iR):
    """G = dx/(4 pi) sum_k [Hz_k (Ey_k + Ey_{k+1}) - Hy_k (Ez_k + Ez_{k+1})]/2 по текущему состоянию."""
    k = np.arange(iL, iR)
    return float(np.sum(sim.Hz[k] * (sim.Ey[k] + sim.Ey[k + 1]) - sim.Hy[k] * (sim.Ez[k] + sim.Ez[k + 1]))) \
        * 0.5 * sim.dx / (4 * math.pi)


def gap_flux(sim, i):
    """T^Y_i за последний шаг: E^{n+1} (текущее) и H^{n+1/2} (Hz_prev, Hy_prev)."""
    return (sim.Ey[i] ** 2 + sim.Ez[i] ** 2 + sim.Hz_prev[i - 1] * sim.Hz_prev[i]
            + sim.Hy_prev[i - 1] * sim.Hy_prev[i]) / (8 * math.pi)


def txx_old(sim, i):
    """Как MenDriveSim::Txx_at: E(t) и среднее H(t + dt/2) соседних узлов."""
    hz = 0.5 * (sim.Hz[i - 1] + sim.Hz[i]); hy = 0.5 * (sim.Hy[i - 1] + sim.Hy[i])
    return (sim.Ey[i] ** 2 + sim.Ez[i] ** 2 + hz * hz + hy * hy) / (8 * math.pi)


def run_gap(sim, omega0, n_periods_total, record_from_period, amp=1.0, ramp_periods=2.0, gap=None,
            cycle_steps=0):
    """Повтор цикла main.cpp: по периодам (с record_from_period) D_T, D_g, R, R_rel, dTxx (старый),
    по циклам PULSE (если cycle_steps > 0) impulse, impulse_old, dG. gap = (iL_A, iR_A, iL, iR)."""
    T = 2 * math.pi / omega0; dt = sim.dt
    nsteps = n_steps(sim, n_periods_total, T); rs = n_steps(sim, record_from_period, T)   # FIX-HC
    spp = max(1, int(round(T / dt)))
    iLA, iRA, iL, iR = gap if gap is not None else gap_nodes(sim)
    per = dict(D_T=[], D_g=[], R=[], R_rel=[], dTxx=[], G=[])
    cyc = dict(impulse=[], impulse_old=[], dG=[], R=[])
    bT = bS = bO = 0.0; bc = 0; G0 = 0.0; cI = cO = 0.0; Gc0 = 0.0
    for n in range(nsteps):
        if n >= rs and bc == 0:
            G0 = gap_momentum(sim, iL, iR); bT = bS = bO = 0.0
        if cycle_steps and n % cycle_steps == 0:
            Gc0 = gap_momentum(sim, iL, iR); cI = cO = 0.0
        sim.step(omega0, amp, ramp_periods, T)
        TR, TL = gap_flux(sim, iR), gap_flux(sim, iL)
        old = txx_old(sim, iRA) - txx_old(sim, iLA)
        if cycle_steps:
            cI += (TR - TL) * dt; cO += old * dt
            if (n + 1) % cycle_steps == 0:
                G1 = gap_momentum(sim, iL, iR)
                cyc['impulse'].append(cI); cyc['impulse_old'].append(cO); cyc['dG'].append(G1 - Gc0)
                cyc['R'].append(cI + G1 - Gc0)
        if n >= rs:
            bT += TR - TL; bS += abs(TR) + abs(TL); bO += old; bc += 1
            if bc == spp:
                G1 = gap_momentum(sim, iL, iR)
                DT = bT / spp; Dg = -(G1 - G0) / (spp * dt)
                per['D_T'].append(DT); per['D_g'].append(Dg); per['R'].append(DT - Dg)
                per['R_rel'].append(abs(DT - Dg) / (bS / spp)); per['dTxx'].append(bO / spp); per['G'].append(G1)
                bc = 0
    return {k: np.array(v) for k, v in per.items()}, {k: np.array(v) for k, v in cyc.items()}



def yee_spectrum(sim):
    """MODES: точный спектр дискретной схемы (линейная часть step без источника) для активной пары sim.
    Матрица шага u^{n+1} = A u^n, u = [E(1..N-1), H(0..N-1)]; собственные значения lam = exp(-i omega dt).
    Возвращает omega (комплексные; Im < 0 -- затухание; численные моды у omega_max = 2/dt asin(dt/dx) видны тоже)."""
    N, dt, dx = sim.N, sim.dt, sim.dx
    TE = sim.upd_TE
    nE = N - 1; n = nE + N
    A = np.zeros((n, n))
    for j in range(n):
        E = np.zeros(N + 1); H = np.zeros(N)
        if j < nE:
            E[1 + j] = 1.0
        else:
            H[j - nE] = 1.0
        En = np.zeros(N + 1)
        if TE:
            En[1:N] = sim.Ca_e[1:N] * E[1:N] - sim.Cb_e[1:N] * (H[1:] - H[:-1])
            Hn = sim.Ca_hz * H - sim.Cb_hz * ((En[1:] - En[:-1]) / dx)
        else:
            En[1:N] = sim.Ca_e[1:N] * E[1:N] + sim.Cb_e[1:N] * (H[1:] - H[:-1])
            Hn = sim.Ca_hy * H + sim.Cb_hy * ((En[1:] - En[:-1]) / dx)
        A[:, j] = np.concatenate([En[1:N], Hn])
    lam = np.linalg.eigvals(A).astype(complex)
    return 1j * np.log(lam) / dt


# ============================================================================
# USERFORCE: numpy-эталон плотности силы пользователя (32.1*), вариант Б, и дискретного баланса Минковского
# (README §13). Повторяет MenDriveSim::uf_* (mendrive_core.cpp) построчно.
# Дискретный импульс (TE; TM -- со знаком минус и (Ez, Hy)):
#   G^n = dx/(4 pi) * sum_k B_k^{n+1/2} (D_k^n + D_{k+1}^n)/2,   D = eps E,  B = H + 4 pi M.
# Схема Йи даёт ТОЧНО  G^{n+1} - G^n = -dt * F^M,  F^M = сумма по ячейкам слагаемых
#   je_i  = s_p J_i Bbar_i dx           (J из дискретного закона Ампера: sigma_e E + сторонний ток)
#   jm_k  = s_p K_k Dbar_k dx           (K из дискретного закона Фарадея: sigma_m H + сторонний + невязка)
#   fe_k  = -(eps_{k+1}-eps_k) E_k E_{k+1} / (8 pi)          (дискретное -E^2 grad eps / 8pi)
#   fm_i  = (M_{i-1} H_i - M_i H_{i-1}) / 2                  (дискретное -H^2 grad mu / 8pi; для M = chi H точно)
#   pec   = +-H B / (8 pi) в крайних ячейках (давление на идеальные проводники x = x_min, x_max)
# s_p = +1 (TE), -1 (TM).  f_dyn: dynP_i = s_p Pdot_i Bbar_i dx, dynM_k = s_p Mdot_k Dbar_k dx.
# По областям (левое тело: H-ячейки [0, iL), правое: [iR, N)):  F_L^M = -T^Y_iL - dG_L/dt,  F_R^M = T^Y_iR - dG_R/dt.
# ============================================================================
class UserForceRef:
    def __init__(self, sim, jm_sign=1.0, include_jump=0, jump_tensor='EH'):
        self.sim = sim
        _, _, self.iL, self.iR = gap_nodes(sim)
        self.s = float(jm_sign); self.inc = int(include_jump); self.jt = jump_tensor
        self.eps = sim.eps_A
        self.fL = int(np.sum(sim.leftB))                        # E-узел грани x = -a
        rb = np.nonzero(sim.rightB)[0]; self.fR = int(rb[0]) if rb.size else -1   # E-узел грани x = +a
        self.M0 = None

    def mag(self):
        s = self.sim
        return (s.mu_yB - 1) * s.Hy / (4 * math.pi), (s.mu_zB - 1) * s.Hz / (4 * math.pi)

    def momentum(self, Ey, Ez, Hy, Hz, My, Mz):
        """(G_L, G_gap, G_R) по текущему состоянию."""
        dx = self.sim.dx; e = self.eps
        g = (Hz + 4 * math.pi * Mz) * 0.5 * (e[:-1] * Ey[:-1] + e[1:] * Ey[1:]) \
            - (Hy + 4 * math.pi * My) * 0.5 * (e[:-1] * Ez[:-1] + e[1:] * Ez[1:])
        g = g * dx / (4 * math.pi)
        return float(np.sum(g[:self.iL])), float(np.sum(g[self.iL:self.iR])), float(np.sum(g[self.iR:]))

    def pre(self):
        s = self.sim
        self.M0 = self.mag()
        return self.momentum(s.Ey, s.Ez, s.Hy, s.Hz, *self.M0)

    def _pol(self, E0, E1, H1, H2, M1, M2, sp, c):
        s = self.sim; dx, dt, N = s.dx, s.dt, s.N; e = self.eps; fp = 4 * math.pi
        B1 = H1 + fp * M1; B2 = H2 + fp * M2
        J = np.zeros(N + 1); J[1:N] = (c * (H1[1:] - H1[:-1]) / dx - e[1:N] * (E1[1:N] - E0[1:N]) / dt) / fp
        K = (c * (E1[1:] - E1[:-1]) / dx - (B2 - B1) / dt) / fp
        Pd = (e - 1) * (E1 - E0) / (fp * dt); Md = (M2 - M1) / dt
        D1 = e * E1
        Bb = np.zeros(N + 1); Bb[1:N] = 0.5 * (B1[:-1] + B1[1:])
        Db = 0.5 * (D1[:-1] + D1[1:])
        P = dict(je=sp * J * Bb * dx, dynP=sp * Pd * Bb * dx, jm=sp * K * Db * dx, dynM=sp * Md * Db * dx,
                 fe=-(e[1:] - e[:-1]) * E1[:-1] * E1[1:] / (8 * math.pi))
        fm = np.zeros(N + 1); fm[1:N] = 0.5 * (M1[:-1] * H1[1:] - M1[1:] * H1[:-1]); P['fm'] = fm
        P['pecL'] = -H1[0] * B1[0] / (8 * math.pi); P['pecR'] = H1[N - 1] * B1[N - 1] / (8 * math.pi)
        # граничные E-узлы iL, iR: только половина Bbar со стороны тела (точность тождества по областям)
        P['jeL_edge'] = sp * J[self.iL] * 0.5 * B1[self.iL - 1] * dx
        P['jeR_edge'] = sp * J[self.iR] * 0.5 * B1[self.iR] * dx
        P['dPL_edge'] = sp * Pd[self.iL] * 0.5 * B1[self.iL - 1] * dx
        P['dPR_edge'] = sp * Pd[self.iR] * 0.5 * B1[self.iR] * dx
        # скачок тензора на гранях x = -a, x = +a (для F_jump_vac)
        def jump(i_face, k_in):
            Ef = E1[i_face]; Hf = 0.5 * (H1[i_face - 1] + H1[i_face])
            ein = e[i_face - 1] if k_in < i_face else e[i_face + 1]
            Bin = Hf + fp * M1[k_in]
            if self.jt == 'M':
                return (ein * Ef * Ef + Hf * Bin) / (8 * math.pi) - (Ef * Ef + Hf * Hf) / (8 * math.pi)
            if self.jt == 'EB':
                return (Bin * Bin - Hf * Hf) / (8 * math.pi)
            return 0.0                                    # EH: касательные E, H непрерывны -> [T] = 0
        P['jumpL'] = jump(self.fL, self.fL - 1) if self.fL > 0 else 0.0     # Pi(in) - Pi(vac)
        P['jumpR'] = -jump(self.fR, self.fR) if self.fR > 0 else 0.0        # Pi(vac) - Pi(in)
        return P

    def post(self):
        """После шага: словарь сил за шаг (по областям) и импульсы (G_L, G_gap, G_R) после шага."""
        s = self.sim; iL, iR, N = self.iL, self.iR, s.N
        M1y, M1z = self.M0; M2y, M2z = self.mag()
        parts = []
        if s.upd_TE: parts.append(self._pol(s.Ey_prev, s.Ey, s.Hz_prev, s.Hz, M1z, M2z, +1.0, -1.0))
        if s.upd_TM: parts.append(self._pol(s.Ez_prev, s.Ez, s.Hy_prev, s.Hy, M1y, M2y, -1.0, +1.0))
        out = {}
        for side in ('L', 'R'):
            acc = dict(je=0.0, jm=0.0, fe=0.0, fm=0.0, dyn=0.0, pec=0.0, jump=0.0)
            for P in parts:
                if side == 'L':
                    acc['je'] += float(np.sum(P['je'][1:iL])) + P['jeL_edge']
                    acc['dyn'] += float(np.sum(P['dynP'][1:iL])) + P['dPL_edge'] + float(np.sum(P['dynM'][:iL]))
                    acc['jm'] += float(np.sum(P['jm'][:iL])); acc['fe'] += float(np.sum(P['fe'][:iL]))
                    acc['fm'] += float(np.sum(P['fm'][1:iL + 1])); acc['pec'] += P['pecL']; acc['jump'] += P['jumpL']
                else:
                    acc['je'] += float(np.sum(P['je'][iR + 1:N])) + P['jeR_edge']
                    acc['dyn'] += float(np.sum(P['dynP'][iR + 1:N])) + P['dPR_edge'] + float(np.sum(P['dynM'][iR:]))
                    acc['jm'] += float(np.sum(P['jm'][iR:])); acc['fe'] += float(np.sum(P['fe'][iR:]))
                    acc['fm'] += float(np.sum(P['fm'][iR:N])); acc['pec'] += P['pecR']; acc['jump'] += P['jumpR']
            out[side] = acc
        G = self.momentum(s.Ey, s.Ez, s.Hy, s.Hz, M2y, M2z)
        self.M0 = (M2y, M2z)
        return out, G

    def combine(self, o):
        """Столбцы periods.csv (мгновенные значения за шаг)."""
        L, R = o['L'], o['R']; s = self.s
        uL = L['je'] + s * L['jm'] + L['fe'] + L['fm'] + L['dyn'] + L['pec'] + self.inc * L['jump']
        uF = R['je'] + s * R['jm'] + R['fe'] + R['fm'] + R['dyn'] + self.inc * R['jump']
        uR = R['pec']
        mL = L['je'] + L['jm'] + L['fe'] + L['fm'] + L['pec']
        mR = R['je'] + R['jm'] + R['fe'] + R['fm'] + R['pec']
        return dict(F_user_left=uL, F_user_ferrite=uF, F_user_right=uR, F_user_sum=uL + uF + uR,
                    F_user_faces=L['fe'] + L['fm'] + R['fe'] + R['fm'], F_user_dyn=L['dyn'] + R['dyn'],
                    F_jump_vac=L['jump'] + R['jump'], F_pec_L=L['pec'], F_M_left=mL, F_M_right=mR, F_M_sum=mL + mR)


UF_COLS = ['F_user_left', 'F_user_ferrite', 'F_user_right', 'F_user_sum', 'F_user_faces', 'F_user_dyn', 'F_jump_vac',
           'F_pec_L', 'F_M_left', 'F_M_right', 'F_M_sum', 'D_T_flux', 'dGb_dt', 'R_M', 'R_M_rel', 'G_L', 'G_R']


def run_user_force(sim, omega0, n_periods_total, record_from_period, amp=1.0, ramp_periods=2.0, **kw):
    """Повтор цикла main.cpp при user_force=1: по периодам (с record_from_period) средние столбцов UF_COLS."""
    T = 2 * math.pi / omega0; dt = sim.dt
    nsteps = n_steps(sim, n_periods_total, T); rs = n_steps(sim, record_from_period, T)   # FIX-HC
    spp = max(1, int(round(T / dt)))
    uf = UserForceRef(sim, **kw)
    per = {k: [] for k in UF_COLS}
    acc = None; bc = 0; Gb0 = 0.0
    for n in range(nsteps):
        G0 = uf.pre()
        if n >= rs and bc == 0:
            acc = {k: 0.0 for k in UF_COLS[:11]}; acc['D_T_flux'] = 0.0; acc['scale'] = 0.0
            Gb0 = G0[0] + G0[2]
        sim.step(omega0, amp, ramp_periods, T)
        o, G1 = uf.post()
        if n >= rs:
            c = uf.combine(o)
            for k in UF_COLS[:11]:
                acc[k] += c[k]
            TR, TL = gap_flux(sim, uf.iR), gap_flux(sim, uf.iL)
            acc['D_T_flux'] += TR - TL
            acc['scale'] += abs(c['F_M_left']) + abs(c['F_M_right']) + abs(TR) + abs(TL)
            bc += 1
            if bc == spp:
                for k in UF_COLS[:11]:
                    per[k].append(acc[k] / spp)
                DT = acc['D_T_flux'] / spp; dGb = (G1[0] + G1[2] - Gb0) / (spp * dt)
                RM = acc['F_M_sum'] / spp - DT + dGb
                per['D_T_flux'].append(DT); per['dGb_dt'].append(dGb); per['R_M'].append(RM)
                per['R_M_rel'].append(abs(RM) / (acc['scale'] / spp + 1e-300))
                per['G_L'].append(G1[0]); per['G_R'].append(G1[2])
                bc = 0
    return {k: np.array(v) for k, v in per.items()}
