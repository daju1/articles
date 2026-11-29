# -*- coding: utf-8 -*-
"""hyst_analysis.py -- сводка прогонов HystRun (окно, ошибки, D_const, силы по областям, эквивалентный Linear)."""
import json
import math
import os

import numpy as np

C_LIGHT = 2.99792458e10
REC = 20


def stats(x):
    """Среднее и ошибка = max(AR(1)-скорр. SEM, |<1-я половина> - <2-я>|/2)."""
    x = np.asarray(x, float); n = x.size; m = float(x.mean())
    d = x - m; ss = float(np.sum(d * d))
    rho = float(np.sum(d[1:] * d[:-1]) / ss) if n > 2 and ss > 0 else 0.0
    rho = min(max(rho, -0.9), 0.99)
    sem = math.sqrt(float(d.var()) / n * (1 + rho) / (1 - rho)) if n > 1 else float('nan')
    h = n // 2
    sys_ = abs(float(x[:h].mean()) - float(x[h:].mean())) / 2 if n >= 4 else 0.0
    return m, max(sem, sys_), dict(sem=sem, sys=sys_, rho=rho)


def dconst(t, G):
    """D_const = -b из МНК G = a + b t (period_sync=1: медленной части нет); ошибка -- max(AR(1), систематика окна)."""
    t = np.asarray(t, float); G = np.asarray(G, float); n = t.size
    A = np.vstack([np.ones(n), t - t.mean()]).T

    def fit(sl):
        c, *_ = np.linalg.lstsq(A[sl], G[sl], rcond=None)
        return c
    c = fit(slice(None)); res = G - A @ c; ss = float(np.sum(res * res))
    rho = float(np.sum(res[1:] * res[:-1]) / ss) if ss > 0 else 0.0
    rho = min(max(rho, -0.9), 0.99)
    s2 = ss / max(1, n - 2); cov = s2 * np.linalg.inv(A.T @ A)
    e_ar = math.sqrt(cov[1, 1]) * math.sqrt((1 + rho) / (1 - rho))
    q = n // 4
    e_sys = max(abs(fit(slice(q, None))[1] - c[1]), abs(fit(slice(0, n - q))[1] - c[1]))
    return -float(c[1]), max(e_ar, e_sys)


def load_per(path):
    z = np.load(path, allow_pickle=False)
    per = {k: np.array(v) for k, v in json.loads(str(z['per_json'])).items()}
    cfg = json.loads(str(z['cfg_json']))
    harm = {k[5:]: np.array(z[k]) for k in z.files if k.startswith('harm_')}
    return per, cfg, harm


def summarize(path, rec=REC):
    per, cfg, harm = load_per(path)
    sl = slice(rec, None)
    o = {'name': os.path.basename(path)[:-4], 'cfg': cfg, 'nper': int(per['P_src'][sl].size)}
    for k in ['P_src', 'Pe', 'Pm', 'Pmag', 'Pnum', 'D_T', 'dTxx_old', 'R_M', 'dGb_dt', 'W']:
        o[k], o[k + '_err'], _ = stats(per[k][sl])
    o['P_diss'] = o['Pe'] + o['Pm'] + o['Pmag']
    o['hyst_fraction'] = o['Pmag'] / o['P_src']; o['Pnum_over_Psrc'] = o['Pnum'] / o['P_src']
    o['bal_rel'] = (o['P_src'] + o['Pnum'] - o['P_diss']) / o['P_src']
    o['D_const'], o['D_const_err'] = dconst(per['t_end'][sl], per['G_gap'][sl])
    o['Gmax'] = float(np.max(np.abs(per['G_gap'][sl])))
    tau = float(per['t_end'][-1] - per['t_end'][rec - 1]) if rec > 0 else float(per['t_end'][-1])
    o['bound_2Gmax_over_tau'] = 2 * o['Gmax'] / tau
    for suf in ['_sp', '_sm']:
        for k in ['F_user_left', 'F_user_ferrite', 'F_user_right', 'F_user_sum', 'F_user_faces', 'F_user_dyn',
                  'F_jump_vac', 'F_pec_L', 'F_M_left', 'F_M_right', 'F_M_sum']:
            o[k + suf], o[k + suf + '_err'], _ = stats(per[k + suf][sl])
    o['R_M_rel_max'] = float(np.max(per['R_M_rel'][sl]))
    o['FM_identity_resid'] = float(np.max(np.abs(per['F_M_sum_sp'][sl] - per['D_T'][sl] + per['dGb_dt'][sl])))
    o['FM_identity_scale'] = float(np.max(np.abs(per['F_M_left_sp'][sl])) + np.max(np.abs(per['D_T'][sl])))
    for suf in ['_sp', '_sm']:
        o['NkW' + suf] = 1e5 * o['F_user_sum' + suf] / (C_LIGHT * o['P_src'])
        o['NkW' + suf + '_err'] = 1e5 * o['F_user_sum' + suf + '_err'] / (C_LIGHT * o['P_src'])
    o['D_const_NkW'] = 1e5 * o['D_const'] / (C_LIGHT * o['P_src'])
    o['Hfer_max'] = float(np.mean(per['Hfer_max'][sl])); o['Mfer_pp'] = float(np.mean(per['Mfer_pp'][sl]))
    for k in ['je', 'jm', 'fe', 'fm', 'dyn', 'pec', 'jump']:
        o['L_' + k] = float(np.mean(per['L_' + k][sl])); o['R_' + k] = float(np.mean(per['R_' + k][sl]))
    o['harm'] = harm
    o['per'] = per
    return o


def fmt(o):
    return (f"{o['name']}: nper={o['nper']} P_src={o['P_src']:.6e}±{o['P_src_err']:.1e} Pmag={o['Pmag']:.4e} "
            f"Pnum={o['Pnum']:.4e} hyst={o['hyst_fraction']:.4%} Pnum/Psrc={o['Pnum_over_Psrc']:.4%} bal={o['bal_rel']:.2e}\n"
            f"   D_T={o['D_T']:.3e}±{o['D_T_err']:.1e} D_const={o['D_const']:.3e}±{o['D_const_err']:.1e} "
            f"F_user_sum(s=+1)={o['F_user_sum_sp']:.5e}±{o['F_user_sum_sp_err']:.1e} (s=-1)={o['F_user_sum_sm']:.5e}"
            f"±{o['F_user_sum_sm_err']:.1e} dyn={o['F_user_dyn_sp']:.5e} F_M={o['F_M_sum_sp']:.3e}±{o['F_M_sum_sp_err']:.1e} "
            f"RMrel={o['R_M_rel_max']:.1e}")


def equiv_linear_params(o, omega0=3.0, sigma_pr=3.0):
    """Эквивалентный линейный феррит по первой гармонике в феррите (README-отчёт §4):
    chi_k = M1_k/H1_k;  mu' = 1 + 4 pi <Re chi>_w,  веса |H1|^2;  sigma_eq = sigma_pr + P_mag/sum(<H^2> dx)
    (тогда sigma_eq <H^2> даёт ту же мощность, что H dM/dt)."""
    h = o['harm']
    H1, M1, H2 = h['H1'], h['M1'], h['H2']
    w = np.abs(H1) ** 2
    chi = M1 / np.where(np.abs(H1) > 0, H1, 1)
    chi_re = float(np.sum(w * chi.real) / np.sum(w))
    N = o['cfg']['N']; dx = 0.8 / N
    s_extra = o['Pmag'] / float(np.sum(H2) * dx)
    return dict(mu=1 + 4 * math.pi * chi_re, sigma_m=sigma_pr + s_extra, chi_re=chi_re, sigma_extra=s_extra,
                chi_im_w=float(np.sum(w * chi.imag) / np.sum(w)))


def fdyn_split(o, omega0=3.0):
    """<dM/dt Dbar> по первой гармонике: полная, chi'-часть и chi''-часть (гистерезисная)."""
    h = o['harm']; H1, M1, D1 = h['H1'], h['M1'], h['D1']
    N = o['cfg']['N']; dx = 0.8 / N
    chi = M1 / np.where(np.abs(H1) > 0, H1, 1)
    tot = 0.5 * np.real(-1j * omega0 * M1 * np.conj(D1)) * dx
    re = 0.5 * np.real(-1j * omega0 * chi.real * H1 * np.conj(D1)) * dx
    im = 0.5 * np.real(-1j * omega0 * 1j * chi.imag * H1 * np.conj(D1)) * dx
    return float(np.sum(tot)), float(np.sum(re)), float(np.sum(im))


if __name__ == '__main__':
    # python3 hyst_analysis.py tmp_hyst/*.npz  -- сводка (окно с периода REC=20)
    import sys
    for f in sys.argv[1:]:
        o = summarize(f)
        print(fmt(o))
        if o['harm']:
            print('   экв. Linear (до подбора sigma):', equiv_linear_params(o), ' f_dyn (1-я гарм.: полная, chi\', chi\'\'):', fdyn_split(o))
