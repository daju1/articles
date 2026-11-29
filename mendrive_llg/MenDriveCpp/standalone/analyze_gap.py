#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
analyze_gap.py -- фит медленной «моды» и постоянной составляющей по periods.csv (README §13.3).

    python3 analyze_gap.py out/<run>            # папка прогона (periods.csv, summary.txt, config_used.txt)
    python3 analyze_gap.py out/<run>/periods.csv --nharm 1 --boot 200 --no-plot

Модель (как gap_fit_slow=1 в ./mendrive):
    G(t) = a + b t + sum_j (A_j cos w_j t + B_j sin w_j t),   D_const = -b;
    для сил F_* (средние за период) фитуется интеграл  I(t) = int F dt = a + F_const t + sum_j (...).
w_j -- минимум RSS на логарифмической сетке [0.2 цикла за запись, 0.98 Найквиста периода] + золотое сечение.
Ошибка: max(МНК * sqrt((1+rho)/(1-rho)) [AR(1) остатков], блочный бутстрэп остатков при фиксированных w_j
(блок = 2 времени корреляции остатков), систематика окна: |b| без первой/последней четверти записи).

Печатает: omega_slow, T_slow, A_slow, предсказание стробоскопического алиасинга 2*omega0
(omega_alias = 2 omega0 |spp dt - T| / (spp dt)), D_const +- err, F_*_const +- err (и в Н/кВт = 1e5 F / (c P_src)),
ближайшие собственные моды резонатора (linear1d.cavity_modes, если есть config_used.txt).
График (matplotlib, Agg): <out>/analyze_gap.png -- G(t) и фит, D_T, остаток, F_user_* (если есть).
Нужны numpy (+ matplotlib для графика).
"""
import argparse
import math
import os
import sys

import numpy as np

C_LIGHT = 2.99792458e10


def read_csv(path):
    with open(path) as f:
        head = [h.strip() for h in f.readline().strip().split(',')]
        rows = []
        for line in f:
            p = line.strip().split(',')
            if len(p) != len(head):
                continue
            rows.append([float(v) for v in p])
    a = np.array(rows) if rows else np.zeros((0, len(head)))
    return {h: a[:, k] for k, h in enumerate(head)}


def read_kv(path):
    d = {}
    if os.path.exists(path):
        with open(path, encoding='utf-8') as f:
            for line in f:
                line = line.split('#', 1)[0].strip()
                if '=' in line:
                    k, v = line.split('=', 1)
                    d[k.strip()] = v.strip()
    return d


def design(t, t0, hs, ws):
    cols = [np.ones_like(t), (t - t0) / hs]
    for w in ws:
        cols += [np.cos(w * (t - t0)), np.sin(w * (t - t0))]
    return np.vstack(cols).T


def rss(t, y, t0, hs, ws):
    X = design(t, t0, hs, ws)
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ c
    return float(r @ r)


def fit_slow(t, y, nharm=1, w_given=None, tau=None, nboot=200, seed=20261129):
    """То же, что slow_fit() в main.cpp. Возвращает dict(b, err, se_ols, se_ar1, se_boot, w, amp, resid, yfit)."""
    t = np.asarray(t, float); y = np.asarray(y, float)
    n = t.size
    if n < 12:
        return None
    t0 = 0.5 * (t[0] + t[-1]); hs = 0.5 * (t[-1] - t[0])
    if tau is None:
        tau = float(np.median(np.diff(t)))
    ws = list(w_given) if w_given is not None else []
    if not ws and nharm > 0:
        wlo, whi = 2 * math.pi * 0.2 / (2 * hs), 0.98 * math.pi / tau
        for _ in range(nharm):
            if not whi > wlo:
                break
            grid = wlo * (whi / wlo) ** (np.arange(1200) / 1199.0)
            best, gb = np.inf, -1
            for g, w in enumerate(grid):
                if any(abs(w / wo - 1) < 2e-3 for wo in ws):
                    continue
                r = rss(t, y, t0, hs, ws + [w])
                if r < best:
                    best, gb = r, g
            if gb < 0:
                break
            lo, hi = grid[max(0, gb - 1)], grid[min(len(grid) - 1, gb + 1)]
            gr = 0.5 * (math.sqrt(5) - 1)
            x1, x2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
            f1, f2 = rss(t, y, t0, hs, ws + [x1]), rss(t, y, t0, hs, ws + [x2])
            for _ in range(60):
                if f1 < f2:
                    hi, x2, f2 = x2, x1, f1; x1 = hi - gr * (hi - lo); f1 = rss(t, y, t0, hs, ws + [x1])
                else:
                    lo, x1, f1 = x1, x2, f2; x2 = lo + gr * (hi - lo); f2 = rss(t, y, t0, hs, ws + [x2])
            ws.append(0.5 * (lo + hi))
    X = design(t, t0, hs, ws)
    Q, R = np.linalg.qr(X)
    c = np.linalg.solve(R, Q.T @ y)
    r = y - X @ c
    p = X.shape[1]
    s2 = float(r @ r) / max(1, n - p)
    Ri = np.linalg.inv(R)
    se_ols = math.sqrt(s2 * float(Ri[1] @ Ri[1])) / hs
    rho = float(r[1:] @ r[:-1]) / float(r @ r) if float(r @ r) > 0 else 0.0
    rho = max(-0.999, min(0.999, rho))
    se_ar1 = se_ols * math.sqrt((1 + rho) / (1 - rho))
    # время корреляции остатков: первый лаг с АКФ < 1/e (не дальше n/4)
    rr = float(r @ r); lag_e = max(1, n // 4)
    for lag in range(1, n // 4 + 1):
        if rr > 0 and float(r[lag:] @ r[:-lag]) / rr < math.exp(-1):
            lag_e = lag; break
    # систематика окна: наклон без первой / без последней четверти записи (w фиксированы)
    def slope_fixed(i0, i1):
        ts, ys = t[i0:i1], y[i0:i1]
        if ts.size <= 2 * len(ws) + 4:
            return float('nan')
        X2 = design(ts, 0.5 * (ts[0] + ts[-1]), 0.5 * (ts[-1] - ts[0]), ws)
        c2, *_ = np.linalg.lstsq(X2, ys, rcond=None)
        return c2[1] / (0.5 * (ts[-1] - ts[0]))
    b0 = c[1] / hs
    dd = [abs(v - b0) for v in (slope_fixed(n // 4, n), slope_fixed(0, n - n // 4)) if np.isfinite(v)]
    se_sys = max(dd) if dd else float('nan')
    se_boot = float('nan')
    if nboot > 0:
        L = max(int(math.ceil(n ** (1 / 3))), 2 * lag_e)
        L = max(1, min(L, n // 4))
        rng = np.random.default_rng(seed)
        yhat = y - r
        bs = []
        for _ in range(nboot):
            starts = rng.integers(0, n - L + 1, size=int(math.ceil(n / L)))
            rs = np.concatenate([r[s:s + L] for s in starts])[:n]
            cs = np.linalg.solve(R, Q.T @ (yhat + rs))
            bs.append(cs[1] / hs)
        se_boot = float(np.std(bs, ddof=1))
    err = max([se_ar1] + [v for v in (se_boot, se_sys) if np.isfinite(v)])
    amp = [math.hypot(c[2 + 2 * j], c[3 + 2 * j]) for j in range(len(ws))]
    return dict(b=c[1] / hs, err=err, se_ols=se_ols, se_ar1=se_ar1, se_boot=se_boot, se_sys=se_sys, rho=rho,
                acf_lag=lag_e, w=ws, amp=amp, resid=r, yfit=X @ c, t=t, y=y)


def integral(t, F, tau):
    """I_k = sum_{m<=k} F_m (t_m - t_{m-1}) (первый шаг -- tau), только конечные значения."""
    m = np.isfinite(t) & np.isfinite(F)
    t, F = t[m], F[m]
    dt = np.diff(np.concatenate([[t[0] - tau], t]))
    dt = np.where(np.abs(dt - tau) < 0.5 * tau, tau, dt)   # шаг = tau (как в main.cpp); иначе -- пропуск строк
    return t, np.cumsum(F * dt)


def main():
    ap = argparse.ArgumentParser(description='фит медленной моды и постоянной составляющей по periods.csv')
    ap.add_argument('path', help='папка прогона или periods.csv')
    ap.add_argument('--nharm', type=int, default=1)
    ap.add_argument('--boot', type=int, default=200)
    ap.add_argument('--skip', type=int, default=0, help='пропустить первые K периодов записи')
    ap.add_argument('--no-plot', action='store_true')
    ap.add_argument('--modes', action='store_true', help='собственные моды резонатора (linear1d.cavity_modes)')
    a = ap.parse_args()
    out = a.path if os.path.isdir(a.path) else os.path.dirname(os.path.abspath(a.path))
    per_path = os.path.join(a.path, 'periods.csv') if os.path.isdir(a.path) else a.path
    d = read_csv(per_path)
    s = read_kv(os.path.join(out, 'summary.txt'))
    c = read_kv(os.path.join(out, 'config_used.txt'))
    t = d['t_end'][a.skip:]
    tau = float(np.median(np.diff(t)))
    omega = float(s.get('omega_res', c.get('omega0', 'nan')))
    dt = float(s.get('dt', 'nan'))
    Psrc = float(s.get('P_src_avg', 'nan'))
    kW = lambda F: 1e5 * F / (C_LIGHT * Psrc) if np.isfinite(Psrc) and Psrc != 0 else float('nan')
    print(f'# {per_path}: периодов {t.size}, tau = spp*dt = {tau:.12g}')
    w_alias = float('nan')
    if np.isfinite(omega) and np.isfinite(dt):
        T = 2 * math.pi / omega
        spp = round(T / dt)
        w_alias = 2 * omega * abs(spp * dt - T) / (spp * dt)
        print(f'omega0 = {omega:.10g}, T/dt = {T / dt:.6f}, spp*dt - T = {spp * dt - T:.4e} -> алиасинг 2*omega0: '
              f'omega_alias = {w_alias:.6e}, T_alias = {2 * math.pi / w_alias if w_alias > 0 else float("inf"):.6g} '
              f'({2 * math.pi / w_alias / tau if w_alias > 0 else float("inf"):.6g} периодов)')
    ws = None
    res = {}
    if 'G_gap' in d:
        G = d['G_gap'][a.skip:]
        m = np.isfinite(G)
        f = fit_slow(t[m], G[m], a.nharm, None, tau, a.boot)
        if f:
            ws = f['w']
            res['G'] = f
            for j, (w, A) in enumerate(zip(f['w'], f['amp'])):
                tag = f'omega_slow{"" if j == 0 else "_" + str(j + 1)}'
                print(f'{tag} = {w:.10e}  (T_slow = {2 * math.pi / w:.6g} = {2 * math.pi / w / tau:.6g} периодов), A = {A:.6e}'
                      + (f';  w/omega_alias - 1 = {w / w_alias - 1:.2e}' if np.isfinite(w_alias) and w_alias > 0 else ''))
            print(f'D_const = -b = {-f["b"]:.6e} +- {f["err"]:.2e}  [МНК {f["se_ols"]:.2e}, AR(1) {f["se_ar1"]:.2e}, '
                  f'бутстрэп {f["se_boot"]:.2e}, окно {f["se_sys"]:.2e}, rho1 = {f["rho"]:.4f}, АКФ 1/e: {f["acf_lag"]} пер.];  '
                  f'{kW(-f["b"]):.4e} +- {kW(f["err"]):.2e} Н/кВт')
            print(f'остаток: rms = {np.sqrt(np.mean(f["resid"] ** 2)):.3e}, max = {np.max(np.abs(f["resid"])):.3e}')
    for nm in ('F_user_sum', 'F_user_left', 'F_user_ferrite', 'F_user_right', 'F_user_faces', 'F_user_dyn',
               'F_jump_vac', 'F_M_sum', 'D_T'):
        if nm not in d:
            continue
        tt, I = integral(t, d[nm][a.skip:], tau)
        f = fit_slow(tt, I, 0 if ws else a.nharm, ws, tau, a.boot)
        if not f:
            continue
        if not ws:
            ws = f['w']
        res[nm] = f
        print(f'{nm + "_const":20s} = {f["b"]: .6e} +- {f["err"]:.2e}   ({kW(f["b"]): .4e} +- {kW(f["err"]):.2e} Н/кВт);'
              f'  среднее по периодам = {np.nanmean(d[nm][a.skip:]): .6e}')
    if a.modes and c:
        try:
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            import linear1d as L1
            g = lambda k, v: float(c.get(k, v))
            lin = c.get('ferrite_model') == 'Linear'
            pol = L1.polarization_of(c.get('excitation_mode', 'magnetic_right'))
            modes = L1.cavity_modes(g('a', 0.2), g('h_l', 0.2), g('h_r', 0.2), pol, sigma_e_left=g('sigma_e_left', 3.0),
                                    sigma_e_ferrite=g('sigma_e_ferrite', 0.0), eps_left=g('eps_left', 1.0),
                                    eps_ferrite=g('eps_ferrite', 1.0), mu_ferrite_yy=g('mu_yy_lin', 1.0),
                                    mu_ferrite_zz=g('mu_zz_lin', 1.0) if lin else 1.0,
                                    sigma_m_ferrite=g('sigma_m_leak', 0.0) if lin else 0.0)
            print('собственные моды резонатора (непрерывная задача, PEC на краях):')
            for w, Q in modes[:6]:
                print(f'   omega = {w.real:.6f} {w.imag:+.6f}i,  Q = {Q:.3f},  |Re omega - omega0| = {abs(w.real - omega):.4g}')
        except Exception as e:   # noqa: BLE001
            print('моды: не удалось (' + str(e) + ')')
    if a.no_plot:
        return 0
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except Exception:
        print('(matplotlib нет -- график пропущен)')
        return 0
    nF = [k for k in ('F_user_sum', 'F_user_dyn', 'F_user_left', 'F_user_ferrite', 'F_M_sum') if k in d]
    fig, ax = plt.subplots(4 if nF else 3, 1, figsize=(10, 12 if nF else 9), sharex=True)
    if 'G' in res:
        f = res['G']
        ax[0].plot(f['t'], f['y'], '.', ms=2, label='G_gap (конец периода)')
        ax[0].plot(f['t'], f['yfit'], '-', lw=1, label='фит a+bt+медл.')
        ax[0].legend(); ax[0].set_ylabel('G_gap')
        ax[2].plot(f['t'], f['resid'], '-', lw=0.6); ax[2].set_ylabel('остаток фита G')
    if 'D_T' in d:
        ax[1].plot(t, d['D_T'][a.skip:], '-', lw=0.6, label='D_T (за период)')
        if 'G' in res:
            ax[1].axhline(-res['G']['b'], color='r', lw=1, label=f'D_const = {-res["G"]["b"]:.2e}')
        ax[1].legend(); ax[1].set_ylabel('D_T')
    if nF:
        for k in nF:
            ax[3].plot(t, d[k][a.skip:], '-', lw=0.6, label=k)
        ax[3].legend(); ax[3].set_ylabel('F за период')
    ax[-1].set_xlabel('t')
    fig.tight_layout()
    png = os.path.join(out, 'analyze_gap.png')
    fig.savefig(png, dpi=120)
    print('график:', png)
    return 0


if __name__ == '__main__':
    sys.exit(main())
