#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
tests/test_user_force.py -- USERFORCE / SYNC / RAMP / FIT (README §13).

  1) numpy-эталон (fdtd1d_ref.UserForceRef): точное дискретное тождество Минковского по областям
     F^M_sum = D_T - d(G_L+G_R)/dt за каждый период (|R_M|/масштаб ~ 1e-16), TE и TM, с eps, mu, sigma_e, sigma_m;
     связи столбцов: F_user_sum = F_M_sum + F_user_dyn (s = 1, без скачка), + F_jump_vac (include_jump = 1),
     F_jump_vac = 0 для тензора EH;
  2) numpy против точного линейного решения (linear1d): средние за период F_M_right = <Pi(a)>, F_M_left = -<Pi(-a)>,
     F_user_dyn = int <f_dyn> по ферриту (заметка NOTE_user_force_vs_vacuum_tensor, вариант Б), давление на PEC --
     сходимость первого порядка по N (границы сред на сетке Йи);
  3) ./mendrive (Linear, user_force=1, ramp_shape=cos2, period_sync=1) против numpy: столбцы F_user_*, F_M_*, R_M;
  4) алиасинг и фит (gap_fit_slow=1): без period_sync медленная «мода» G_gap имеет частоту 2*omega0|spp dt - T|/(spp dt);
     с period_sync=1 её амплитуда падает на порядки; фит C++ совпадает с analyze_gap.fit_slow;
  5) умолчания: новые параметры, заданные явно по умолчанию, дают побайтно те же файлы; user_force=1 не меняет прежних
     столбцов periods.csv и строк summary.txt; Preisach с user_force=1 -- тождество выполняется (невязка неявного шага в K).
Запуск: make test (или python3 tests/test_user_force.py; без ./mendrive выполняются только 1--2).
"""
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import fdtd1d_ref as FD       # noqa: E402
import linear1d as L1         # noqa: E402
import analyze_gap as AG      # noqa: E402

EXE = os.path.join(ROOT, 'mendrive')
MAT = dict(sigma_e_left=3.0, sigma_e_ferrite=0.0, eps_left=1.0, eps_ferrite=2.0)
LIN = dict(mu_yy_lin=3.0, mu_zz_lin=3.0, sigma_m_leak=0.3)
GEOM = dict(N=80, a=0.2, h_l=0.2, h_r=0.2, dt_frac=0.2)
SRC = dict(skin_depth=0.06)
OMEGA = 3.0
UFC = ['F_user_left', 'F_user_ferrite', 'F_user_right', 'F_user_sum', 'F_user_faces', 'F_user_dyn', 'F_jump_vac',
       'F_pec_L', 'F_M_left', 'F_M_right', 'F_M_sum', 'D_T_flux', 'dGb_dt', 'R_M']


def flag(ok):
    return 'OK' if ok else 'FAIL'


def sync_dt(N, dt_frac, omega=OMEGA, a=0.2, h_l=0.2, h_r=0.2):
    """Как synced_dt() в main.cpp: dt = T / ceil(T / (dt_frac*dx))."""
    dx = ((a + h_r) - (-(a + h_l))) / N
    T = 2 * math.pi / omega
    return T / max(1, math.ceil(T / (dt_frac * dx) - 1e-9))


def read_csv(path):
    with open(path) as f:
        head = f.readline().strip().split(',')
        rows = [l.strip().split(',') for l in f if l.strip()]
    return {h: np.array([float(r[k]) for r in rows]) for k, h in enumerate(head)}


def read_summary(path):
    d = {}
    with open(path) as f:
        for line in f:
            if '=' in line and not line.startswith('#'):
                k, v = line.strip().split('=', 1)
                d[k] = v
    return d


def run_mendrive(out_dir, kv):
    cmd = [EXE] + [f'{k}={v}' for k, v in kv.items()] + [f'out_dir={out_dir}']
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout); print(r.stderr)
        raise RuntimeError('mendrive завершился с ошибкой')
    return r.stdout


def lin_kv(mode, **over):
    kv = dict(GEOM); kv.update(MAT); kv.update(LIN); kv.update(SRC)
    kv.update(excitation_mode=mode, ferrite_model='Linear', polarization='auto', omega0=OMEGA, amp=1.0,
              ramp_periods=2.0, n_periods_total=6, record_from_period=1, last_frac=0.5, ts_every=0,
              fft_bins=0, fft_harmonics=1, fields_snap_phases='', fields_harm='', gap_diag=1)
    kv.update(over)
    return kv


def test_identity():
    print('--- 1) numpy: точное тождество F^M_sum = D_T - d(G_L+G_R)/dt и связи столбцов')
    ok_all = True
    for mode in ('jm_z_right', 'je_z_left', 'je_y_left'):
        for (s, inc, jt) in ((1, 0, 'EH'), (-1, 1, 'M'), (1, 1, 'EB')):
            sim = FD.FDTD1D(excitation_mode=mode, **GEOM, **MAT, **LIN, **SRC, ramp_shape='cos2')
            per = FD.run_user_force(sim, OMEGA, 5, 1, jm_sign=s, include_jump=inc, jump_tensor=jt)
            sc = float(np.max(np.abs(per['F_M_left'])) + np.max(np.abs(per['F_M_right']))) + 1e-300
            rr = float(np.max(per['R_M_rel']))
            extra = per['F_user_sum'] - per['F_M_sum'] - per['F_user_dyn'] - inc * per['F_jump_vac']
            # при s = -1 разница -- удвоенный член j_m x D (не проверяется), при s = 1 -- ноль
            d_rel = float(np.max(np.abs(extra))) / sc if s == 1 else 0.0
            ok = rr < 1e-13 and d_rel < 1e-12 and (jt != 'EH' or float(np.max(np.abs(per['F_jump_vac']))) == 0.0)
            ok_all &= ok
            print(f'   {mode:10s} s={s:+d} jump={inc} {jt:2s}: max|R_M|/масштаб = {rr:.1e}; |F_user-F_M-F_dyn-jump|/масштаб = '
                  f'{d_rel:.1e}; посл. период: F_user_sum = {per["F_user_sum"][-1]: .4e}, F_M_sum = {per["F_M_sum"][-1]: .4e}, '
                  f'F_dyn = {per["F_user_dyn"][-1]: .4e}, F_jump_vac = {per["F_jump_vac"][-1]: .3e} [{flag(ok)}]')
    return ok_all


def analytic(mode, omega=OMEGA, a=0.2, h_l=0.2, h_r=0.2):
    """Средние за период из точного линейного решения (вариант Б)."""
    eps, mu = MAT['eps_ferrite'], LIN['mu_zz_lin']
    f = L1.solve_linear(omega, a, h_l, h_r, mode, amp=1.0, skin_depth=SRC['skin_depth'], sigma_e_left=MAT['sigma_e_left'],
                        eps_left=MAT['eps_left'], eps_ferrite=eps, mu_ferrite_yy=LIN['mu_yy_lin'],
                        mu_ferrite_zz=LIN['mu_zz_lin'], sigma_m_ferrite=LIN['sigma_m_leak'])
    pol = L1.polarization_of(mode)
    E, H = ('Ey', 'Hz') if pol == 'TE' else ('Ez', 'Hy')
    Pi = lambda F: (abs(F[E][0]) ** 2 + abs(F[H][0]) ** 2) / (16 * math.pi)
    xg, wg = np.polynomial.legendre.leggauss(400)
    x = a + (xg + 1) / 2 * h_r; w = wg * h_r / 2
    F = f(x)
    sp = 1.0 if pol == 'TE' else -1.0
    dyn = sp * float(np.sum(w * (omega * (eps - mu) / (8 * math.pi)) * np.imag(F[E] * np.conj(F[H]))))
    Fe = f(np.array([a + h_r - 1e-12]))
    return dict(F_M_right=Pi(f(np.array([a]))), F_M_left=-Pi(f(np.array([-a]))), F_user_dyn=dyn,
                F_user_right=mu * abs(Fe[H][0]) ** 2 / (16 * math.pi))


def test_analytic():
    print('--- 2) numpy против точного линейного решения (средние за период; period_sync, ramp cos2)')
    ok_all = True
    for mode in ('jm_z_right', 'je_z_left'):
        an = analytic(mode)
        errs = {}
        for N in (80, 160):
            g = dict(GEOM, N=N)
            sim = FD.FDTD1D(excitation_mode=mode, **g, **MAT, **LIN, **SRC, ramp_shape='cos2',
                            dt_override=sync_dt(N, GEOM['dt_frac']))
            per = FD.run_user_force(sim, OMEGA, 12, 8)
            errs[N] = {k: abs(float(np.mean(per[k][-4:])) - v) / abs(v) for k, v in an.items()}
        for k in an:
            e80, e160 = errs[80][k], errs[160][k]
            ok = e160 < 0.06 and (e160 < 0.75 * e80 or e160 < 0.01)   # 1-й порядок; при e ~ 1e-3 -- смена знака ошибки
            ok_all &= ok
            print(f'   {mode:10s} {k:12s}: точное = {an[k]: .6e}; отн. ошибка N=80: {e80:.2e}, N=160: {e160:.2e} '
                  f'(порядок {math.log2(e80 / e160) if e160 > 0 else float("inf"):.2f}) [{flag(ok)}]')
    return ok_all


def test_cpp():
    print('--- 3) ./mendrive (Linear, user_force=1) против numpy')
    ok_all = True
    cases = [('jm_z_right', dict(), dict()),
             ('je_z_left', dict(user_force_jm_sign=-1, user_force_include_jump=1, user_force_jump_tensor='M'),
              dict(jm_sign=-1, include_jump=1, jump_tensor='M')),
             ('je_y_left', dict(user_force_jump_tensor='EB'), dict(jump_tensor='EB'))]
    for mode, kv_over, uf_kw in cases:
        out = os.path.join(HERE, 'out_uf_' + mode)
        run_mendrive(out, lin_kv(mode, user_force=1, ramp_shape='cos2', period_sync=1, **kv_over))
        per = read_csv(os.path.join(out, 'periods.csv'))
        s = read_summary(os.path.join(out, 'summary.txt'))
        sim = FD.FDTD1D(excitation_mode=mode, **GEOM, **MAT, **LIN, **SRC, ramp_shape='cos2',
                        dt_override=sync_dt(GEOM['N'], GEOM['dt_frac']))
        ref = FD.run_user_force(sim, OMEGA, 6, 1, **uf_kw)
        n = min(len(ref['F_user_sum']), len(per['F_user_sum']))
        sc = float(np.max(np.abs(ref['F_M_left'])) + np.max(np.abs(ref['F_M_right']))) + 1e-300
        dmax = max(float(np.max(np.abs(per[k][:n] - ref[k][:n]))) for k in UFC) / sc
        rr = float(np.max(per['R_M_rel'][:n]))
        ok = n >= 4 and dmax < 1e-8 and rr < 1e-12 and abs(float(s['R_M_window'])) < 1e-12 * sc * 1e3
        ok_all &= ok
        print(f'   {mode:10s} {str(kv_over):75s}: периодов {n}; max|C++ - numpy|/масштаб = {dmax:.1e}; '
              f'max|R_M|/масштаб (C++) = {rr:.1e}; F_user_sum_avg = {float(s["F_user_sum_avg"]): .4e} [{flag(ok)}]')
    return ok_all


def test_sync_fit():
    print('--- 4) алиасинг 2*omega0 и фит медленной моды (gap_fit_slow=1): без и с period_sync')
    base = lin_kv('jm_z_right', dt_frac=0.5, n_periods_total=2400, record_from_period=50, gap_fit_slow=1,
                  gap_fit_boot=50, user_force=1, ramp_shape='cos2')
    res = {}
    for ps in (0, 1):
        out = os.path.join(HERE, f'out_uf_fit_sync{ps}')
        run_mendrive(out, dict(base, period_sync=ps))
        res[ps] = (read_summary(os.path.join(out, 'summary.txt')), read_csv(os.path.join(out, 'periods.csv')))
    s0, p0 = res[0]; s1, _ = res[1]
    w0, wal = float(s0['omega_slow']), float(s0['omega_alias_2w0'])
    A0, A1 = float(s0['A_slow']), float(s1['A_slow'])
    ok1 = s0['slow_is_alias_2w0'] == '1' and abs(w0 / wal - 1) < 1e-3
    ok2 = A1 < 1e-3 * A0
    t = p0['t_end']; tau = float(np.median(np.diff(t)))
    f = AG.fit_slow(t, p0['G_gap'], 1, None, tau, 0)
    ok3 = abs(f['w'][0] / w0 - 1) < 1e-5 and abs(-f['b'] - float(s0['D_const'])) <= 0.05 * float(s0['D_const_err']) + 1e-15
    print(f'   period_sync=0: omega_slow = {w0:.6e}, omega_alias_2w0 = {wal:.6e} (отн. {w0 / wal - 1:.1e}), A_slow = {A0:.3e}, '
          f'T_slow = {float(s0["T_slow_periods"]):.0f} периодов [{flag(ok1)}]')
    print(f'   period_sync=1: A_slow = {A1:.3e} (подавление в {A0 / max(A1, 1e-300):.1e} раз) [{flag(ok2)}]')
    print(f'   C++ vs analyze_gap.fit_slow: omega {f["w"][0]:.8e} vs {w0:.8e}; D_const {-f["b"]:.4e} vs {float(s0["D_const"]):.4e} '
          f'+- {float(s0["D_const_err"]):.1e} [{flag(ok3)}]')
    print(f'   D_const (sync=0) = {float(s0["D_const"]):.3e} +- {float(s0["D_const_err"]):.1e}; (sync=1) = {float(s1["D_const"]):.3e} '
          f'+- {float(s1["D_const_err"]):.1e}; F_user_sum_const (sync=1) = {float(s1["F_user_sum_const"]):.4e} '
          f'+- {float(s1["F_user_sum_const_err"]):.1e}')
    return ok1 and ok2 and ok3


def test_defaults():
    print('--- 5) умолчания не меняют результатов; user_force=1 -- только новые столбцы/строки')
    base = dict(N=40, ferrite_model='Preisach', n_hyst_pr=51, excitation_mode='magnetic_right', omega0=3.0,
                n_periods_total=5, record_from_period=1, amp=1.0, ts_every=5, ts_last_periods=2, fft_bins=20,
                fields_snap_phases='', fields_harm='')
    defaults = dict(ramp_shape='linear', period_sync=0, user_force=0, user_force_jm_sign=1, user_force_include_jump=0,
                    user_force_jump_tensor='EH', gap_fit_slow=0, gap_fit_nharm=1, gap_fit_boot=200)
    oa, ob, oc = (os.path.join(HERE, 'out_uf_def_' + x) for x in 'abc')
    run_mendrive(oa, dict(base))
    run_mendrive(ob, dict(base, **defaults))
    run_mendrive(oc, dict(base, user_force=1))

    def body(path, skip=('wall_time_s', 'peak_rss_mb')):
        with open(path, 'rb') as f:
            return [l for l in f.read().splitlines() if not any(l.startswith(k.encode()) for k in skip)]
    ok = True
    for fn in ('periods.csv', 'timeseries.csv', 'harmonics.csv', 'loop.csv', 'spectrum.csv', 'summary.txt'):
        same = body(os.path.join(oa, fn)) == body(os.path.join(ob, fn))
        ok &= same
        print(f'   без новых параметров vs явные умолчания: {fn:15s} побайтно {"равны" if same else "РАЗНЫЕ"}')
    pa = body(os.path.join(oa, 'periods.csv')); pc = body(os.path.join(oc, 'periods.csv'))
    na = len(pa[0].split(b','))
    same_cols = len(pa) == len(pc) and all(c.split(b',')[:na] == a.split(b',') for a, c in zip(pa, pc))
    sa = body(os.path.join(oa, 'summary.txt')); sc = set(body(os.path.join(oc, 'summary.txt')))
    subset = all(l in sc for l in sa)
    ts_same = body(os.path.join(oa, 'timeseries.csv')) == body(os.path.join(oc, 'timeseries.csv'))
    s = read_summary(os.path.join(oc, 'summary.txt'))
    per = read_csv(os.path.join(oc, 'periods.csv'))
    rr = float(np.nanmax(per['R_M_rel']))
    ok2 = same_cols and subset and ts_same and rr < 1e-10
    ok &= ok2
    print(f'   user_force=1: прежние {na} столбцов periods.csv совпадают: {same_cols}; timeseries.csv тот же: {ts_same}; '
          f'строки summary.txt сохранены: {subset}; Preisach max|R_M|/масштаб = {rr:.1e}; '
          f'F_user_sum_avg = {float(s["F_user_sum_avg"]): .4e} [{flag(ok2)}]')
    return ok


def main():
    ok = test_identity()
    ok &= test_analytic()
    if os.path.exists(EXE):
        ok &= test_cpp()
        ok &= test_sync_fit()
        ok &= test_defaults()
    else:
        print('(нет ./mendrive -- пункты 3--5 пропущены; соберите: make)')
    print('\nИТОГ test_user_force:', 'OK' if ok else 'ЕСТЬ РАСХОЖДЕНИЯ')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
