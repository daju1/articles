#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
tests/test_gap_identity.py -- GAP/WAVE/PULSE: проверки диагностики импульса в зазоре (README §12).

  1) numpy-эталон (fdtd1d_ref.py, линейная модель, TE и TM, sine и saw): точное дискретное тождество
     D_T = D_g за каждый период, |R|/scale ~ 1e-16 (float64);
  2) формы сигнала: saw_rev(phi) = saw(-phi) (по построению) и = -saw(phi) (нечётность), нормировка rms/peak,
     нулевое среднее square_asym, непрерывность saw со сглаженным сбросом;
  3) ./mendrive (Linear) против numpy: столбцы D_T, D_g, dTxx, R_rel в periods.csv (sine, saw, harm2 с
     обращением времени), pulses.csv (импульсный режим) -- совпадение до ~1e-9 от масштаба потока;
  4) умолчания: gap_diag=0 + явно заданные умолчания новых параметров дают побайтно те же файлы, что
     gap_diag=0 без них; при gap_diag=1 прежние 12 столбцов periods.csv и прежние строки summary.txt те же.
Запуск: make test (или python3 tests/test_gap_identity.py; без ./mendrive выполняются только 1--2).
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

EXE = os.path.join(ROOT, 'mendrive')
MAT = dict(sigma_e_left=3.0, sigma_e_ferrite=0.0, eps_left=1.0, eps_ferrite=2.0)
LIN = dict(mu_yy_lin=3.0, mu_zz_lin=3.0, sigma_m_leak=0.3)
GEOM = dict(N=80, a=0.2, h_l=0.2, h_r=0.2, dt_frac=0.2)
SRC = dict(skin_depth=0.06)
OMEGA, NPER, REC = 3.0, 8, 2


def flag(ok):
    return 'OK' if ok else 'FAIL'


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


def run_mendrive(out_dir, kv, extra=()):
    cmd = [EXE] + [f'{k}={v}' for k, v in kv.items()] + list(extra) + [f'out_dir={out_dir}']
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout); print(r.stderr)
        raise RuntimeError('mendrive завершился с ошибкой')
    return r.stdout


def lin_kv(mode, **over):
    kv = dict(GEOM); kv.update(MAT); kv.update(LIN); kv.update(SRC)
    kv.update(excitation_mode=mode, ferrite_model='Linear', polarization='auto', omega0=OMEGA, amp=1.0,
              ramp_periods=2.0, n_periods_total=NPER, record_from_period=REC, last_frac=0.5, ts_every=0,
              fft_bins=0, fft_harmonics=1, fields_snap_phases='', fields_harm='', gap_diag=1)
    kv.update(over)
    return kv


def test_numpy():
    print('--- 1) numpy-эталон: точное дискретное тождество в зазоре (float64)')
    ok_all = True
    for mode in ('jm_z_right', 'je_z_left'):   # TE (магнитный источник справа) и TM (электрический слева)
        for wf in ('sine', 'saw'):
            sim = FD.FDTD1D(excitation_mode=mode, **GEOM, **MAT, **LIN, **SRC, waveform=FD.Waveform(wf))
            per, _ = FD.run_gap(sim, OMEGA, NPER, REC)
            rr = float(np.max(per['R_rel']))
            ok = rr < 1e-13
            ok_all &= ok
            print(f'   {mode:11s} {wf:5s}: max|R|/scale = {rr:.2e} [{flag(ok)}];  последний период: '
                  f'D_T = {per["D_T"][-1]: .4e}, D_g = {per["D_g"][-1]: .4e}, dTxx(старый) = {per["dTxx"][-1]: .4e}')
    return ok_all


def test_waveforms():
    print('--- 2) формы сигнала')
    ok_all = True
    rng = np.random.default_rng(1)
    phis = rng.uniform(-60, 60, 2000)
    saw, rev = FD.Waveform('saw'), FD.Waveform('saw_rev')
    d1 = max(abs(rev(p) - saw(-p)) for p in phis)
    d2 = max(abs(rev(p) + saw(p)) for p in phis)
    tr = FD.Waveform('harm2', time_reverse=1); h2 = FD.Waveform('harm2')
    d3 = max(abs(tr(p) - h2(-p)) for p in phis)
    ok = d1 < 1e-12 and d2 < 1e-12 and d3 < 1e-12
    ok_all &= ok
    print(f'   saw_rev(phi) - saw(-phi): {d1:.1e};  saw_rev + saw: {d2:.1e} (saw нечётна -> обращение = смена знака);'
          f'  harm2 rev: {d3:.1e} [{flag(ok)}]')
    for name, kw in (('saw', {}), ('square_asym', dict(duty=0.25)), ('harm2', {})):
        for norm in ('rms', 'peak'):
            w = FD.Waveform(name, norm=norm, **kw)
            target = (w.rms - 1 / math.sqrt(2)) if norm == 'rms' else (w.peak - 1)
            ok = abs(target) < 1e-12 and abs(w.mean) < 1e-9
            ok_all &= ok
            print(f'   {name:11s} norm={norm:4s}: scale={w.scale:.6f} rms={w.rms:.6f} peak={w.peak:.6f} '
                  f'mean={w.mean:.1e} [{flag(ok)}]')
    # непрерывность и наклон saw на краях сглаженного сброса (e = 0.05): шаг значения ~ наклон * du
    du = 1e-7
    jumps = [abs(saw.raw(u + du) - saw.raw(u)) / du for u in (0.475 - du / 2, 0.525 - du / 2, 0.5 - du / 2)]
    ok = abs(jumps[0] - 2) < 1e-4 and abs(jumps[1] - 2) < 1e-4 and abs(jumps[2] - (1.5 - 0.05) * 2 / 0.05) < 1e-3
    ok_all &= ok
    print(f'   saw: |dw/du| на стыках = {jumps[0]:.6f}, {jumps[1]:.6f} (ожидается 2), в центре сброса = {jumps[2]:.3f} (= (3/2 - e)*2/e = 58) '
          f'[{flag(ok)}]')
    T = 2 * math.pi / OMEGA
    e = [FD.pulse_envelope(t * T, T, on=3, off=2, cycles=2, edge=1) for t in (0.0, 0.5, 1.5, 2.9999, 3.5, 5.5, 10.2, 11.0)]
    ok = e[0] == 0 and 0 < e[1] < 1 and e[2] == 1 and e[3] < 1e-6 and e[4] == 0 and e[5] > 0.0 and e[6] == 0 and e[7] == 0
    ok_all &= ok
    print(f'   pulse_envelope: {np.round(e, 4).tolist()} [{flag(ok)}]')
    return ok_all


def compare_per(tag, out, sim_kwargs):
    s = read_summary(os.path.join(out, 'summary.txt'))
    per = read_csv(os.path.join(out, 'periods.csv'))
    iL, iR = int(s['gap_iL']), int(s['gap_iR'])
    sim = FD.FDTD1D(**sim_kwargs)
    iLA, iRA, _, _ = FD.gap_nodes(sim)
    ref, _ = FD.run_gap(sim, OMEGA, NPER, REC, gap=(iLA, iRA, iL, iR))
    sc = float(np.max(np.abs(ref['D_T']))) + float(np.max(np.abs(ref['dTxx']))) + 1e-300
    n = min(len(ref['D_T']), len(per['D_T']))
    dDT = float(np.max(np.abs(per['D_T'][:n] - ref['D_T'][:n]))) / sc
    dDg = float(np.max(np.abs(per['D_g'][:n] - ref['D_g'][:n]))) / sc
    dold = float(np.max(np.abs(per['dTxx'][:n] - ref['dTxx'][:n]))) / sc
    rr = float(np.max(per['R_rel'][:n]))
    ok = dDT < 1e-8 and dDg < 1e-8 and dold < 1e-8 and rr < 1e-12 and s['gap_exact'] == '1'
    print(f'   {tag:28s}: периодов {n}; |D_T - numpy| = {dDT:.1e}, |D_g - numpy| = {dDg:.1e}, '
          f'|dTxx - numpy| = {dold:.1e} (от max|D_T|+max|dTxx|); max|R|/scale (C++) = {rr:.1e} [{flag(ok)}]')
    return ok


def test_cpp():
    print('--- 3) ./mendrive (Linear) против numpy')
    ok_all = True
    cases = [
        ('jm_z_right sine', 'jm_z_right', {}, {}),
        ('je_z_left saw (TM)', 'je_z_left', dict(src_waveform='saw'), dict(waveform=FD.Waveform('saw'))),
        ('je_y_left harm2 rev peak', 'je_y_left', dict(src_waveform='harm2', src_time_reverse=1, src_norm='peak'),
         dict(waveform=FD.Waveform('harm2', time_reverse=1, norm='peak'))),
        ('jm_z_right square_asym d=0.3', 'jm_z_right', dict(src_waveform='square_asym', src_duty=0.3, src_edge=0.08),
         dict(waveform=FD.Waveform('square_asym', duty=0.3, edge=0.08))),
    ]
    for tag, mode, kv_over, sim_over in cases:
        out = os.path.join(HERE, 'out_gap_' + tag.split()[0] + '_' + tag.split()[1])
        run_mendrive(out, lin_kv(mode, **kv_over))
        kw = dict(excitation_mode=mode, **GEOM, **MAT, **LIN, **SRC); kw.update(sim_over)
        ok_all &= compare_per(tag, out, kw)
    # PULSE
    out = os.path.join(HERE, 'out_gap_pulse')
    pk = dict(src_cycles=2, src_on_periods=3, src_off_periods=3, src_pulse_edge=1)
    run_mendrive(out, lin_kv('jm_z_right', n_periods_total=13, record_from_period=0, **pk))
    pul = read_csv(os.path.join(out, 'pulses.csv'))
    s = read_summary(os.path.join(out, 'summary.txt'))
    sim = FD.FDTD1D(excitation_mode='jm_z_right', **GEOM, **MAT, **LIN, **SRC,
                    pulse=dict(on=3, off=3, cycles=2, edge=1.0))
    T = 2 * math.pi / OMEGA
    cs = int(s['pulse_cycle_steps'])
    assert cs == int(np.round(6 * T / sim.dt))
    _, cyc = FD.run_gap(sim, OMEGA, 13, 0, cycle_steps=cs)
    sc = float(np.max(np.abs(cyc['impulse_old']))) + 1e-300
    n = min(len(cyc['impulse']), len(pul['impulse']))
    di = float(np.max(np.abs(pul['impulse'][:n] - cyc['impulse'][:n]))) / sc
    do = float(np.max(np.abs(pul['impulse_old'][:n] - cyc['impulse_old'][:n]))) / sc
    rr = float(np.max(np.abs(pul['R_rel'][:n])))
    ok = n == 2 and di < 1e-8 and do < 1e-8 and rr < 1e-12
    ok_all &= ok
    print(f'   PULSE (2 цикла 3+3 периода)   : impulse = {pul["impulse"][:n]}, impulse_old = {pul["impulse_old"][:n]}; '
          f'|.-numpy| = {di:.1e}, {do:.1e}; max R_rel = {rr:.1e} [{flag(ok)}]')
    return ok_all


def test_defaults():
    print('--- 4) умолчания не меняют результатов')
    base = dict(N=40, ferrite_model='Preisach', n_hyst_pr=51, excitation_mode='magnetic_right', omega0=3.0,
                n_periods_total=5, record_from_period=1, amp=1.0, ts_every=5, ts_last_periods=2, fft_bins=20,
                fields_snap_phases='', fields_harm='')
    defaults = dict(src_waveform='sine', src_norm='rms', src_edge='0.05', src_duty='0.5', src_time_reverse=0,
                    src_h2='0.5', src_h2_phase='0.7853981633974483', src_cycles=0, src_on_periods=0,
                    src_off_periods=0, src_pulse_edge=1, tensor_correction='none')
    oa, ob, oc = (os.path.join(HERE, 'out_gap_def_' + x) for x in 'abc')
    run_mendrive(oa, dict(base, gap_diag=0))
    run_mendrive(ob, dict(base, gap_diag=0, **defaults))
    run_mendrive(oc, dict(base))   # gap_diag=1 по умолчанию

    def body(path, skip=('wall_time_s', 'peak_rss_mb')):
        with open(path, 'rb') as f:
            return [l for l in f.read().splitlines() if not any(l.startswith(k.encode()) for k in skip)]
    ok = True
    for fn in ('periods.csv', 'timeseries.csv', 'harmonics.csv', 'loop.csv', 'spectrum.csv', 'summary.txt'):
        same = body(os.path.join(oa, fn)) == body(os.path.join(ob, fn))
        ok &= same
        print(f'   gap_diag=0: без новых параметров vs явные умолчания: {fn:15s} побайтно {"равны" if same else "РАЗНЫЕ"}')
    pa = body(os.path.join(oa, 'periods.csv')); pc = body(os.path.join(oc, 'periods.csv'))
    same12 = len(pa) == len(pc) and all(c.split(b',')[:12] == a.split(b',') for a, c in zip(pa, pc))
    sa = body(os.path.join(oa, 'summary.txt')); sc = set(body(os.path.join(oc, 'summary.txt')))
    subset = all(l in sc for l in sa)
    ok &= same12 and subset
    print(f'   gap_diag=1: прежние 12 столбцов periods.csv совпадают: {same12}; все строки summary.txt (gap_diag=0) '
          f'присутствуют без изменений: {subset} [{flag(same12 and subset)}]')
    return ok


def main():
    ok = test_numpy()
    ok &= test_waveforms()
    if os.path.exists(EXE):
        ok &= test_cpp()
        ok &= test_defaults()
    else:
        print('(нет ./mendrive -- пункты 3, 4 пропущены; соберите: make)')
    print('\nИТОГ test_gap_identity:', 'OK' if ok else 'ЕСТЬ РАСХОЖДЕНИЯ')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
