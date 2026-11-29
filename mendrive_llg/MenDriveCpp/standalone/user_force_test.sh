#!/usr/bin/env bash
# user_force_test.sh -- USERFORCE/SYNC/FIT (README §13): сила по объёмной формуле пользователя (32.1*), вариант Б,
# на стенки и феррит; постоянный поток D_const через зазор после фита медленной моды; сводная таблица.
#
#   ./docker/run.sh bash user_force_test.sh                                   # Linear N=80/160/320 (минуты) + Preisach (часы)
#   ./docker/run.sh env SKIP_PR=1 bash user_force_test.sh                     # только Linear
#   ./docker/run.sh env SKIP_LIN=1 PR_NS="160 320" PR_NN="4 20" bash user_force_test.sh   # сходимость Preisach по N и n_newton
#   ./docker/run.sh env MU_LIN=3 EPS_F=2 bash user_force_test.sh              # Linear с mu, eps != 1 (f_dyn != 0)
#   ./docker/run.sh env TABLE_ONLY=1 bash user_force_test.sh                  # только таблица по готовым out/
#
# Переменные: LIN_NS ("80 160 320"), LIN_AMP (5), NPER_LIN (2000), REC_LIN (200), MU_LIN (1), EPS_F (1),
#             PR_NS ("160"), PR_NN ("20"), PR_AMPS ("30"), NHYST (2001), NPER_PR (3000), REC_PR (500),
#             RAMP (cos2), RAMP_P (5), SYNC (1), JM_SIGN (1), JUMP (0), JT (EH), THREADS (4), OUT (out/user_force_test),
#             EXTRA ("key=val ..."), SKIP_LIN, SKIP_PR, TABLE_ONLY.
# Базовый конфиг -- examples/notebook_preisach_magnetic.cfg (magnetic_right, sigma_e_left = sigma_m_leak = 3, omega0 = 3).
set -e
cd "$(dirname "$0")"
[ -x ./mendrive ] || make mendrive

CFG=examples/notebook_preisach_magnetic.cfg
LIN_NS=${LIN_NS:-"80 160 320"}; LIN_AMP=${LIN_AMP:-5}; NPER_LIN=${NPER_LIN:-2000}; REC_LIN=${REC_LIN:-200}
MU_LIN=${MU_LIN:-1}; EPS_F=${EPS_F:-1}
PR_NS=${PR_NS:-"160"}; PR_NN=${PR_NN:-"20"}; PR_AMPS=${PR_AMPS:-"30"}; NHYST=${NHYST:-2001}
NPER_PR=${NPER_PR:-3000}; REC_PR=${REC_PR:-500}
RAMP=${RAMP:-cos2}; RAMP_P=${RAMP_P:-5}; SYNC=${SYNC:-1}; JM_SIGN=${JM_SIGN:-1}; JUMP=${JUMP:-0}; JT=${JT:-EH}
THREADS=${THREADS:-4}; OUT=${OUT:-out/user_force_test}; EXTRA=${EXTRA:-}
mkdir -p "$OUT"
COMMON="omega0=3 ramp_shape=$RAMP ramp_periods=$RAMP_P period_sync=$SYNC user_force=1 user_force_jm_sign=$JM_SIGN \
user_force_include_jump=$JUMP user_force_jump_tensor=$JT gap_diag=1 gap_fit_slow=1 ts_every=0 fft_bins=0 \
fields_snap_phases= fields_harm= threads=$THREADS"

run() {   # run <dir> <args...>
    local d="$1"; shift
    echo "--- $d"
    ./mendrive -c $CFG $COMMON "$@" out_dir="$d" $EXTRA > "$d.log" 2>&1 || { echo "ошибка:"; tail -20 "$d.log"; exit 1; }
    grep -E '^\[main\] (FIT|USERFORCE|GAP)' "$d.log" || true
}

if [ -z "$TABLE_ONLY" ]; then
    if [ -z "$SKIP_LIN" ]; then
        echo "=== Linear (mu_zz=mu_yy=$MU_LIN, eps_ferrite=$EPS_F), amp=$LIN_AMP, N in {$LIN_NS}, $NPER_LIN периодов (запись с $REC_LIN)"
        for N in $LIN_NS; do
            run "$OUT/lin_N$N" N=$N ferrite_model=Linear amp=$LIN_AMP mu_zz_lin=$MU_LIN mu_yy_lin=$MU_LIN eps_ferrite=$EPS_F \
                n_periods_total=$NPER_LIN record_from_period=$REC_LIN
        done
    fi
    if [ -z "$SKIP_PR" ]; then
        echo "=== Preisach n_hyst_pr=$NHYST, amp in {$PR_AMPS}, N in {$PR_NS}, n_newton in {$PR_NN}, $NPER_PR периодов (ЧАСЫ)"
        for A in $PR_AMPS; do for N in $PR_NS; do for NN in $PR_NN; do
            run "$OUT/pr_A${A}_N${N}_nn${NN}" N=$N ferrite_model=Preisach n_hyst_pr=$NHYST amp=$A n_newton=$NN \
                n_periods_total=$NPER_PR record_from_period=$REC_PR
        done; done; done
    fi
fi

python3 - "$OUT" <<'PY'
import glob, math, os, re, sys
out = sys.argv[1]

def summ(d):
    r = {}
    p = os.path.join(d, 'summary.txt')
    if not os.path.exists(p):
        return None
    for l in open(p, encoding='utf-8'):
        if '=' in l and not l.startswith('#'):
            k, v = l.strip().split('=', 1)
            try: r[k] = float(v)
            except ValueError: r[k] = v
    return r

def cfg(d):
    r = {}
    for l in open(os.path.join(d, 'config_used.txt'), encoding='utf-8'):
        if '=' in l:
            k, v = l.strip().split('=', 1); r[k] = v
    return r

runs = []
for d in sorted(glob.glob(os.path.join(out, '*'))):
    if not os.path.isdir(d): continue
    s = summ(d)
    if s is None: continue
    c = cfg(d)
    runs.append((os.path.basename(d), c, s))
if not runs:
    print('нет готовых прогонов в', out); sys.exit(0)

g = lambda s, k: s.get(k, float('nan')) if isinstance(s.get(k, float('nan')), float) else float('nan')
hdr = ('прогон', 'N', 'nn', 'amp', 'P_src', 'гист.доля', 'P_num/Psrc', 'D_const', '+-', 'F_user_sum_c', '+-', 'F_user_dyn',
       'F_M_sum_c', '+-', 'max|R_M|', 'Н/кВт(Fu)', 'A_slow', 'алиас')
lines = ['Сводная таблица USERFORCE (const -- фит a+bt+медл. по periods.csv; Н/кВт = 1e5 F/(c P_src)):',
         '  '.join(f'{h:>12s}' for h in hdr)]
for name, c, s in runs:
    row = [name[:12], c.get('N', '?'), c.get('n_newton', '?'), c.get('amp', '?')]
    Ps = g(s, 'P_src_avg')
    vals = (Ps, g(s, 'hyst_fraction'), g(s, 'P_num_over_P_src'), g(s, 'D_const'), g(s, 'D_const_err'),
            g(s, 'F_user_sum_const'), g(s, 'F_user_sum_const_err'), g(s, 'F_user_dyn_avg'),
            g(s, 'F_M_sum_const'), g(s, 'F_M_sum_const_err'), g(s, 'R_M_rel_max_period'),
            g(s, 'F_user_sum_const_N_per_kW'), g(s, 'A_slow'))
    lines.append('  '.join(f'{x:>12s}' for x in row) + '  ' + '  '.join(f'{v:12.4e}' for v in vals)
                 + f'  {str(int(g(s, "slow_is_alias_2w0"))) if g(s, "slow_is_alias_2w0") == g(s, "slow_is_alias_2w0") else "?":>12s}')
lines.append('')
lines.append('Критерий кандидата (README §13.6): F_user_sum_const сходится по N и n_newton, |const| >> err (> 5 err),')
lines.append('и растёт с долей гистерезиса при фиксированной P_src; иначе -- численный/модельный артефакт или ноль.')
def series(pref):
    return [(n, c, s) for n, c, s in runs if n.startswith(pref)]
for pref, key in (('lin_', 'N'), ('pr_', 'N')):
    S = series(pref)
    if len(S) < 1: continue
    lines.append(f'  серия {pref}*:')
    prev = None
    for n, c, s in sorted(S, key=lambda r: (r[1].get('amp'), int(r[1].get('n_newton', 0)), int(r[1].get('N', 0)))):
        v, e, P = g(s, 'F_user_sum_const'), g(s, 'F_user_sum_const_err'), g(s, 'P_src_avg')
        sig = abs(v) > 5 * e if e == e else False
        conv = '' if prev is None else f'; изм. к предыдущему: {abs(v - prev) / max(abs(v), 1e-300):.2e}'
        lines.append(f'    {n:28s} F_user_sum/P_src = {v / P if P else float("nan"): .4e}, значим: {"да" if sig else "нет"}'
                     f' (|const|/err = {abs(v) / e if e else float("inf"):.1f}), гист.доля = {g(s, "hyst_fraction"):.3e}{conv}')
        prev = v
txt = '\n'.join(lines)
print(txt)
open(os.path.join(out, 'user_force_table.txt'), 'w', encoding='utf-8').write(txt + '\n')
print('\nтаблица:', os.path.join(out, 'user_force_table.txt'))
PY
