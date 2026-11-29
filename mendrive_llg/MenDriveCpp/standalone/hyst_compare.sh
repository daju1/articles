#!/usr/bin/env bash
# hyst_compare.sh -- проверка гистерезиса (REPORT_hysteresis_check_2026-11-29.md, README §14):
# Preisach (magnetic_right = jm_z_right, TE) при amp=5 (доля гистерезиса ~0.2 %) и amp=30 (~16 %), решатели
# preisach_solver=cpp (прежний) и exact (FIX-HC), знаки user_force_jm_sign=+1 и -1, плюс эквивалентный Linear
# (mu_eff, sigma_eq подобраны numpy-эталоном на тот же P_diss; см. отчёт §4) с теми же параметрами; сводная таблица.
#
#   ./docker/run.sh bash hyst_compare.sh                         # N=80 и 160 (часы: Preisach N=160 cpp ~1-2 ч на прогон)
#   ./docker/run.sh env NS=80 bash hyst_compare.sh               # быстрый вариант (N=80)
#   ./docker/run.sh env SOLVERS=exact SIGNS=1 bash hyst_compare.sh
#   ./docker/run.sh env TABLE_ONLY=1 bash hyst_compare.sh        # только таблица по готовым out/
#
# Переменные: NS ("80 160"), AMPS ("5 30"), SOLVERS ("cpp exact"), SIGNS ("1 -1"), NN (20), NHYST (2001),
#             NPER (600), REC (100), RAMP_P (5), THREADS (4), OUT (out/hyst_compare), SKIP_LIN, SKIP_PR, TABLE_ONLY, EXTRA.
# Базовый конфиг -- examples/notebook_preisach_magnetic.cfg (sigma_e_left = sigma_m_leak_pr = 3, omega0 = 3).
# Окно: period_sync=1 (ровно spp шагов на период) -> медленной части нет; D_const и *_const -- фит C++ (gap_fit_slow=1).
set -e
cd "$(dirname "$0")"
[ -x ./mendrive ] || make mendrive

CFG=examples/notebook_preisach_magnetic.cfg
NS=${NS:-"80 160"}; AMPS=${AMPS:-"5 30"}; SOLVERS=${SOLVERS:-"cpp exact"}; SIGNS=${SIGNS:-"1 -1"}
NN=${NN:-20}; NHYST=${NHYST:-2001}; NPER=${NPER:-600}; REC=${REC:-100}; RAMP_P=${RAMP_P:-5}
THREADS=${THREADS:-4}; OUT=${OUT:-out/hyst_compare}; EXTRA=${EXTRA:-}
mkdir -p "$OUT"
COMMON="omega0=3 ramp_shape=cos2 ramp_periods=$RAMP_P period_sync=1 user_force=1 gap_diag=1 gap_fit_slow=1 \
ts_every=0 fft_bins=0 fields_snap_phases= fields_harm= threads=$THREADS n_periods_total=$NPER record_from_period=$REC"

# эквивалентный Linear: mu_eff = 1 + 4 pi <Re chi>_|H1|^2, sigma_eq -- тот же P_diss (numpy, preisach_ref/hyst_analysis;
# для exact: P_diss = P_src). Ключ: <N>_<amp>_<solver>.
declare -A MU SIG
MU[80_5_exact]=1.07252;  SIG[80_5_exact]=3.013552
MU[80_30_exact]=5.45286; SIG[80_30_exact]=4.058921
MU[160_5_exact]=1.07410; SIG[160_5_exact]=3.013267
MU[160_30_exact]=5.49301; SIG[160_30_exact]=4.064572
MU[80_5_cpp]=1.07391;    SIG[80_5_cpp]=2.983054
MU[80_30_cpp]=5.61118;   SIG[80_30_cpp]=3.502906
MU[160_5_cpp]=1.07575;   SIG[160_5_cpp]=2.979310
MU[160_30_cpp]=6.12267;  SIG[160_30_cpp]=1.821385

run() {   # run <dir> <args...>
    local d="$1"; shift
    if [ -f "$d/summary.txt" ]; then echo "--- $d (готов)"; return; fi
    echo "--- $d"
    ./mendrive -c $CFG $COMMON "$@" out_dir="$d" $EXTRA > "$d.log" 2>&1 || { echo "ошибка:"; tail -20 "$d.log"; exit 1; }
    grep -E '^\[main\] (FIT|USERFORCE|GAP)' "$d.log" || true
}

if [ -z "$TABLE_ONLY" ]; then
    for N in $NS; do for A in $AMPS; do for SV in $SOLVERS; do
        if [ -z "$SKIP_PR" ]; then
            for S in $SIGNS; do
                run "$OUT/pr_${SV}_A${A}_N${N}_s${S}" N=$N ferrite_model=Preisach n_hyst_pr=$NHYST n_newton=$NN amp=$A \
                    preisach_solver=$SV user_force_jm_sign=$S
            done
        fi
        if [ -z "$SKIP_LIN" ]; then
            k="${N}_${A}_${SV}"
            if [ -n "${MU[$k]}" ]; then
                for S in $SIGNS; do
                    run "$OUT/lin_${SV}_A${A}_N${N}_s${S}" N=$N ferrite_model=Linear amp=$A mu_zz_lin=${MU[$k]} \
                        mu_yy_lin=${MU[$k]} sigma_m_leak=${SIG[$k]} user_force_jm_sign=$S n_periods_total=$((REC + 100))
                done
            fi
        fi
    done; done; done
fi

python3 - "$OUT" <<'PY'
import glob, os, sys
out = sys.argv[1]
def summ(d):
    p = os.path.join(d, 'summary.txt')
    if not os.path.exists(p): return None
    r = {}
    for l in open(p, encoding='utf-8'):
        if '=' in l and not l.startswith('#'):
            k, v = l.strip().split('=', 1)
            try: r[k] = float(v)
            except ValueError: r[k] = v
    return r
nan = float('nan')
g = lambda s, k: s.get(k, nan) if isinstance(s.get(k, nan), float) else nan
rows = []
for d in sorted(glob.glob(os.path.join(out, '*'))):
    if os.path.isdir(d):
        s = summ(d)
        if s: rows.append((os.path.basename(d), s))
if not rows:
    print('нет готовых прогонов в', out); sys.exit(0)
hdr = ('прогон', 'P_src', 'гист.доля', 'P_num/Psrc', 'D_const', '+-', 'F_user_sum_c', '+-', 'F_left', 'F_ferrite', 'F_right',
       'F_dyn', 'F_faces', 'F_M_sum', 'Fu/P_src', 'Н/кВт', 'max|R_M|')
L = ['Сводная таблица hyst_compare (const -- фит C++ по periods.csv при period_sync=1; Н/кВт = 1e5 F/(c P_src)):',
     '  '.join(f'{h:>13s}' for h in hdr)]
for n, s in rows:
    P = g(s, 'P_src_avg'); F = g(s, 'F_user_sum_const')
    if F != F: F = g(s, 'F_user_sum_avg')
    v = (P, g(s, 'hyst_fraction'), g(s, 'P_num_over_P_src'), g(s, 'D_const'), g(s, 'D_const_err'), F,
         g(s, 'F_user_sum_const_err'), g(s, 'F_user_left_avg'), g(s, 'F_user_ferrite_avg'), g(s, 'F_user_right_avg'),
         g(s, 'F_user_dyn_avg'), g(s, 'F_user_faces_avg'), g(s, 'F_M_sum_avg'), F / P if P else nan,
         g(s, 'F_user_sum_N_per_kW'), g(s, 'R_M_rel_max_period'))
    L.append(f'{n[:24]:>24s}  ' + '  '.join(f'{x:13.5e}' for x in v))
L.append('')
L.append('Критерий кандидата (README §13.6, §14): F_user_sum_const сходится по N, n_newton (и n_hyst_pr), |const| > 5 err,')
L.append('P_num/P_src << гист.доли; отличие Preisach от эквивалентного Linear (тот же P_diss) должно расти с долей гистерезиса.')
by = {n: s for n, s in rows}
for n, s in rows:
    if not n.startswith('pr_'): continue
    ln = 'lin_' + n[3:]
    if ln in by:
        a = g(s, 'F_user_sum_const'); b = g(by[ln], 'F_user_sum_const')
        if b != b: b = g(by[ln], 'F_user_sum_avg')
        P = g(s, 'P_src_avg')
        L.append(f'  {n:26s} F_user_sum: Preisach {a: .5e}, экв. Linear {b: .5e}, разность/P_src {(a - b) / P: .4e}; '
                 f'гист.доля {g(s, "hyst_fraction"):.4f}, P_num/P_src {g(s, "P_num_over_P_src"):.4f}')
txt = '\n'.join(L)
print(txt)
open(os.path.join(out, 'hyst_compare_table.txt'), 'w', encoding='utf-8').write(txt + '\n')
print('\nтаблица:', os.path.join(out, 'hyst_compare_table.txt'))
PY
