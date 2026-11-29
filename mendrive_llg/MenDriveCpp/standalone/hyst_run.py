# -*- coding: utf-8 -*-
"""
hyst_run.py -- длинные прогоны numpy-эталона Preisach / Linear (TE, jm_z_right) с диагностикой README §12-13
кусками по времени (состояние в .npz). Добавляется в конец бандла после preisach_ref.py.
FIX-HC2: model='Preisach2D' (n_grid) -- PreisachEngine2D, состояние rows (pr2_K, pr2_fr).
Пер-периодные величины (period_sync=1: блок = ровно T):
  P_src, Pe (sigma_e E^2), Pm (sigma_m H^2), Pmag (H dM/dt), Pnum, W_field, D_T (точное T^Y), dTxx_old, G_gap(конец),
  F_* (UF_COLS[:11]) для s = +1 и s = -1, dGb_dt, R_M, G_L, G_R, Hfer_max.
"""
import json
import math
import time

import numpy as np

from fdtd1d_ref import FDTD1D, gap_flux, gap_momentum, gap_nodes, txx_old
from preisach_ref import PreisachSim, UserForcePreisach, sync_dt

UFK = ['F_user_left', 'F_user_ferrite', 'F_user_right', 'F_user_sum', 'F_user_faces', 'F_user_dyn', 'F_jump_vac',
       'F_pec_L', 'F_M_left', 'F_M_right', 'F_M_sum']
PER_KEYS = (['t_end', 'P_src', 'Pe', 'Pm', 'Pmag', 'Pnum', 'W', 'D_T', 'dTxx_old', 'G_gap', 'dGb_dt', 'R_M', 'R_M_rel',
             'G_L', 'G_R', 'Hfer_max', 'Mfer_pp']
            + [k + '_sp' for k in UFK] + [k + '_sm' for k in UFK])
SIDE_KEYS = ['je', 'jm', 'fe', 'fm', 'dyn', 'pec', 'jump']
PER_KEYS = PER_KEYS + ['L_' + k for k in SIDE_KEYS] + ['R_' + k for k in SIDE_KEYS]


class LinearSim(FDTD1D):
    """Эквивалентный линейный феррит (как ferrite_model=Linear в C++): mu_zz, sigma_m в ферритовых ячейках."""

    def __init__(self, N=160, mu=1.0, sigma_m=3.0, dt_override=0.0, ramp_shape='cos2', **kw):
        super().__init__(N=N, excitation_mode='jm_z_right', polarization='auto', sigma_e_left=3.0,
                         mu_yy_lin=mu, mu_zz_lin=mu, sigma_m_leak=sigma_m, ramp_shape=ramp_shape,
                         dt_override=dt_override, **kw)
        self.fer = np.nonzero(self.rightB)[0]
        self.sigma_m = sigma_m; self.mu = mu
        self.sig_e_A = np.where(self.leftA, 3.0, 0.0)
        self.Mz = (self.mu_zB - 1) * self.Hz / (4 * math.pi)
        self.p_mag = 0.0; self.p_num = 0.0

    def step(self, omega0, amp, ramp_periods, T):
        Hz_old = self.Hz.copy()
        super().step(omega0, amp, ramp_periods, T)
        self.Mz = (self.mu_zB - 1) * self.Hz / (4 * math.pi)
        return -float(np.sum(self.j * 0.5 * (Hz_old + self.Hz) * self.dx))

    def diss_parts(self):
        pe = float(np.sum(self.sig_e_A * (self.Ey ** 2 + self.Ez ** 2) * self.dx))
        pm = self.sigma_m * float(np.sum((self.Hy[self.fer] ** 2 + self.Hz[self.fer] ** 2) * self.dx))
        return pe, pm, 0.0

    def field_energy(self):
        return float((np.sum(self.Ey ** 2) + np.sum(self.mu_zB * self.Hz ** 2)) * self.dx / (8 * math.pi))

    def get_state(self):
        return {k: np.array(getattr(self, k), copy=True) for k in
                ('Ey', 'Ez', 'Hy', 'Hz', 'Ey_prev', 'Ez_prev', 'Hy_prev', 'Hz_prev')} | {'t': np.array(self.t)}

    def set_state(self, d):
        for k in ('Ey', 'Ez', 'Hy', 'Hz', 'Ey_prev', 'Ez_prev', 'Hy_prev', 'Hz_prev'):
            setattr(self, k, np.array(d[k], dtype=float))
        self.t = float(d['t'])
        self.Mz = (self.mu_zB - 1) * self.Hz / (4 * math.pi)


def make_sim(cfg):
    dt = sync_dt(cfg['N'], cfg['omega0']) if cfg.get('period_sync', 1) else 0.0
    if cfg['model'] == 'Preisach':
        return PreisachSim(N=cfg['N'], n_hyst_pr=cfg['n_hyst'], n_newton=cfg['n_newton'], solver=cfg.get('solver', 'cpp'),
                           ramp_shape=cfg.get('ramp_shape', 'cos2'), dt_override=dt, rng_impl=cfg.get('rng', 'libstdc++'))
    if cfg['model'] == 'Preisach2D':   # FIX-HC2: PreisachEngine2D (rows), n_grid узлов на ось
        return PreisachSim(N=cfg['N'], model='Preisach2D', n_grid=cfg.get('n_grid', 41), n_newton=cfg['n_newton'],
                           solver=cfg.get('solver', 'cpp'), ramp_shape=cfg.get('ramp_shape', 'cos2'), dt_override=dt)
    return LinearSim(N=cfg['N'], mu=cfg['mu'], sigma_m=cfg['sigma_m'], dt_override=dt, ramp_shape=cfg.get('ramp_shape', 'cos2'))


class HystRun:
    def __init__(self, cfg):
        self.cfg = dict(cfg)
        self.sim = make_sim(cfg)
        s = self.sim
        self.T = 2 * math.pi / cfg['omega0']
        self.spp = int(round(self.T / s.dt))
        self.nsteps = int(cfg['n_periods'] * self.T / s.dt)
        self.uf = UserForcePreisach(s, jm_sign=1.0)
        self.iLA, self.iRA, self.iL, self.iR = gap_nodes(s)
        self.uf.pre()
        self.n = 0
        self.per = {k: [] for k in PER_KEYS}
        self._reset_block()
        self.harm = None          # первая гармоника H, M в феррите за последний период (для эквивалентного Linear)

    def _reset_block(self):
        s = self.sim
        self.b = {k: 0.0 for k in ['P_src', 'Pe', 'Pm', 'Pmag', 'Pnum', 'D_T', 'dTxx_old', 'scale', 'Hmax']}
        for side in 'LR':
            for c in SIDE_KEYS:
                self.b[side + '_' + c] = 0.0
        self.Gb0 = None
        self.Mmin = np.full(s.fer.size, np.inf); self.Mmax = -self.Mmin
        self.hacc = None

    def run(self, budget_s):
        s, uf, b, cfg = self.sim, self.uf, self.b, self.cfg
        t0 = time.time()
        om, amp, rp, T = cfg['omega0'], cfg['amp'], cfg['ramp_periods'], self.T
        dt = s.dt
        harm_on = cfg.get('harm', 1)
        fer = s.fer
        while self.n < self.nsteps and time.time() - t0 < budget_s:
            b = self.b
            if self.Gb0 is None:
                G = uf.momentum(s.Ey, s.Ez, s.Hy, s.Hz, *uf.M0)
                self.Gb0 = G[0] + G[2]
            Ps = s.step(om, amp, rp, T)
            o, G1 = uf.post()
            L, R = o['L'], o['R']
            pe, pm, pg = s.diss_parts()
            b['P_src'] += Ps; b['Pe'] += pe; b['Pm'] += pm; b['Pmag'] += pg; b['Pnum'] += s.p_num
            TR, TL = gap_flux(s, self.iR), gap_flux(s, self.iL)
            b['D_T'] += TR - TL
            b['dTxx_old'] += txx_old(s, self.iRA) - txx_old(s, self.iLA)
            for c in SIDE_KEYS:
                b['L_' + c] += L[c]; b['R_' + c] += R[c]
            mL = L['je'] + L['jm'] + L['fe'] + L['fm'] + L['pec']
            mR = R['je'] + R['jm'] + R['fe'] + R['fm'] + R['pec']
            b['scale'] += abs(mL) + abs(mR) + abs(TR) + abs(TL)
            Hf = s.Hz[fer]
            hm = float(np.max(np.abs(Hf)))
            if hm > b['Hmax']:
                b['Hmax'] = hm
            Mf = s.Mz[fer]
            np.minimum(self.Mmin, Mf, out=self.Mmin); np.maximum(self.Mmax, Mf, out=self.Mmax)
            if harm_on:
                tt = s.t + 0.5 * dt      # H^{n+3/2}, M^{n+3/2}; первая гармоника в конвенции exp(-i w t)
                z = complex(math.cos(om * tt), math.sin(om * tt))
                ze = complex(math.cos(om * s.t), math.sin(om * s.t))     # E^{n+1}
                if self.hacc is None:
                    self.hacc = [np.zeros(fer.size, complex), np.zeros(fer.size, complex), np.zeros(fer.size), 0.0, 0.0,
                                 np.zeros(fer.size, complex)]
                self.hacc[0] += Hf * z; self.hacc[1] += Mf * z; self.hacc[2] += Hf * Hf
                self.hacc[3] += pg
                self.hacc[5] += 0.5 * (s.Ey[fer] + s.Ey[fer + 1]) * ze
            self.n += 1
            if self.n % self.spp == 0:
                self._close_block(G1)
        return self.n >= self.nsteps

    def _close_block(self, G1):
        s, b, sp = self.sim, self.b, float(self.spp)
        tau = self.spp * s.dt
        P = self.per
        P['t_end'].append(s.t)
        for k in ['P_src', 'Pe', 'Pm', 'Pmag', 'Pnum', 'D_T', 'dTxx_old']:
            P[k].append(b[k] / sp)
        P['W'].append(s.field_energy())
        P['G_gap'].append(gap_momentum(s, self.iL, self.iR))
        A = {k: b[k] / sp for k in b}
        mL = A['L_je'] + A['L_jm'] + A['L_fe'] + A['L_fm'] + A['L_pec']
        mR = A['R_je'] + A['R_jm'] + A['R_fe'] + A['R_fm'] + A['R_pec']
        dGb = (G1[0] + G1[2] - self.Gb0) / tau
        RM = mL + mR - A['D_T'] + dGb
        P['dGb_dt'].append(dGb); P['R_M'].append(RM); P['R_M_rel'].append(abs(RM) / (A['scale'] + 1e-300))
        P['G_L'].append(G1[0]); P['G_R'].append(G1[2]); P['Hfer_max'].append(b['Hmax'])
        P['Mfer_pp'].append(float(np.max(self.Mmax - self.Mmin)))
        for sg, suf in ((1.0, '_sp'), (-1.0, '_sm')):
            uL = A['L_je'] + sg * A['L_jm'] + A['L_fe'] + A['L_fm'] + A['L_dyn'] + A['L_pec']
            uF = A['R_je'] + sg * A['R_jm'] + A['R_fe'] + A['R_fm'] + A['R_dyn']
            uR = A['R_pec']
            vals = dict(F_user_left=uL, F_user_ferrite=uF, F_user_right=uR, F_user_sum=uL + uF + uR,
                        F_user_faces=A['L_fe'] + A['L_fm'] + A['R_fe'] + A['R_fm'], F_user_dyn=A['L_dyn'] + A['R_dyn'],
                        F_jump_vac=A['L_jump'] + A['R_jump'], F_pec_L=A['L_pec'], F_M_left=mL, F_M_right=mR, F_M_sum=mL + mR)
            for k in UFK:
                P[k + suf].append(vals[k])
        for k in SIDE_KEYS:
            P['L_' + k].append(A['L_' + k]); P['R_' + k].append(A['R_' + k])
        if self.hacc is not None:
            self.harm = dict(H1=self.hacc[0] * 2 / sp, M1=self.hacc[1] * 2 / sp, H2=self.hacc[2] / sp, Pmag=self.hacc[3] / sp,
                             D1=self.hacc[5] * 2 / sp)
        self._reset_block()

    # ---------------- сохранение / загрузка ----------------
    def save(self, path):
        d = {'sim_' + k: v for k, v in self.sim.get_state().items()}
        d['uf_M0y'], d['uf_M0z'] = self.uf.M0
        d['n'] = np.array(self.n)
        d['per_json'] = np.array(json.dumps({k: list(map(float, v)) for k, v in self.per.items()}))
        d['cfg_json'] = np.array(json.dumps(self.cfg))
        d['blk_json'] = np.array(json.dumps({k: float(v) for k, v in self.b.items()}))
        d['Gb0'] = np.array(np.nan if self.Gb0 is None else self.Gb0)
        d['Mmin'] = self.Mmin; d['Mmax'] = self.Mmax
        if self.harm is not None:
            for k, v in self.harm.items():
                d['harm_' + k] = np.array(v)
        if self.hacc is not None:
            d['hacc0'], d['hacc1'], d['hacc2'] = self.hacc[0], self.hacc[1], self.hacc[2]
            d['hacc3'] = np.array([self.hacc[3], self.hacc[4]]); d['hacc5'] = self.hacc[5]
        np.savez(path, **d)

    @classmethod
    def load(cls, path):
        z = np.load(path, allow_pickle=False)
        cfg = json.loads(str(z['cfg_json']))
        r = cls(cfg)
        r.sim.set_state({k[4:]: z[k] for k in z.files if k.startswith('sim_')})
        r.uf.M0 = (np.array(z['uf_M0y']), np.array(z['uf_M0z']))
        r.n = int(z['n'])
        r.per = {k: list(v) for k, v in json.loads(str(z['per_json'])).items()}
        for k in PER_KEYS:
            r.per.setdefault(k, [])
        r.b = json.loads(str(z['blk_json']))
        g = float(z['Gb0']); r.Gb0 = None if g != g else g
        r.Mmin = np.array(z['Mmin']); r.Mmax = np.array(z['Mmax'])
        if 'harm_H1' in z.files:
            r.harm = {k[5:]: (z[k] if z[k].ndim else float(z[k])) for k in z.files if k.startswith('harm_')}
        if 'hacc0' in z.files:
            r.hacc = [np.array(z['hacc0']), np.array(z['hacc1']), np.array(z['hacc2']), float(z['hacc3'][0]), float(z['hacc3'][1]),
                      np.array(z['hacc5'])]
        return r


if __name__ == '__main__':
    # python3 hyst_run.py <имя> key=val ... [budget=секунд] [dir=tmp_hyst]  -- продолжаемый прогон (состояние <dir>/<имя>.npz)
    # пример: python3 hyst_run.py prX_A30_N80 model=Preisach N=80 amp=30 solver=exact n_periods=170
    #         python3 hyst_run.py p2X_A30_N80_g41 model=Preisach2D n_grid=41 N=80 amp=30 solver=exact n_periods=170
    import os
    import sys
    name = sys.argv[1]
    cfg = dict(model='Preisach', N=80, n_hyst=2001, n_newton=20, omega0=3.0, amp=5.0, ramp_periods=5.0, n_periods=170,
               period_sync=1, ramp_shape='cos2', solver='cpp', mu=1.0, sigma_m=3.0, n_grid=41)
    budget, d = 1e18, 'tmp_hyst'
    for kv in sys.argv[2:]:
        k, v = kv.split('=', 1)
        if k == 'budget': budget = float(v); continue
        if k == 'dir': d = v; continue
        old = cfg.get(k)
        cfg[k] = (int(v) if isinstance(old, int) else float(v) if isinstance(old, float) else v)
    os.makedirs(d, exist_ok=True)
    f = os.path.join(d, name + '.npz')
    r = HystRun.load(f) if os.path.exists(f) else HystRun(cfg)
    fin = r.run(budget)
    r.save(f)
    print(name, 'шаг', r.n, '/', r.nsteps, 'периодов', len(r.per['P_src']), 'готов' if fin else 'продолжить тем же вызовом')
