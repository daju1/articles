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


if __name__ == '__main__':
    test_rng(); test_fast_vs_naive(); test_regression(); test_exact(); test_nsteps(); test_mendrive()
    print('\nИТОГ test_hyst_check:', 'OK' if OK else 'FAIL')
    sys.exit(0 if OK else 1)
