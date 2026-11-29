#!/usr/bin/env bash
# saw_test.sh -- WAVE/GAP: три прогона sine / saw / saw_rev при РАВНОЙ средней мощности источника P_src
# (README §12.3, §12.7). Сначала короткие калибровочные прогоны подбирают amp для saw и saw_rev так, чтобы
# P_src совпала с P_src(sine, AMP) (2 итерации amp *= sqrt(P_sine/P)), затем полные прогоны и сводная таблица.
#
#   ./docker/run.sh bash saw_test.sh                              # умолчания ниже (~30 мин при N=160)
#   ./docker/run.sh env N=80 NHYST=201 NPER=200 bash saw_test.sh  # быстрый вариант (docker не видит env хоста)
#   ./docker/run.sh env N=320 NPER=600 REC=150 bash saw_test.sh   # сходимость по N
#
# Переменные: N (160), NPER (400 периодов), REC (100), CAL (60 периодов калибровки), CAL_IT (2),
#             AMP (5), NHYST (2001), THREADS (4), EDGE (0.05), OUT (out/saw_test_N$N), EXTRA ("key=val ...").
set -e
cd "$(dirname "$0")"
[ -x ./mendrive ] || make mendrive

CFG=examples/saw_test.cfg
N=${N:-160}; NPER=${NPER:-400}; REC=${REC:-100}; CAL=${CAL:-60}; CAL_IT=${CAL_IT:-2}
AMP=${AMP:-5}; NHYST=${NHYST:-2001}; THREADS=${THREADS:-4}; EDGE=${EDGE:-0.05}
OUT=${OUT:-out/saw_test_N$N}; EXTRA=${EXTRA:-}
mkdir -p "$OUT"

run() {   # run <out_dir> <waveform> <amp> <n_periods_total> <record_from_period>
    ./mendrive -c $CFG N=$N n_hyst_pr=$NHYST threads=$THREADS src_edge=$EDGE \
        src_waveform=$2 amp=$3 n_periods_total=$4 record_from_period=$5 out_dir=$1 $EXTRA > "$1.log" 2>&1 \
        || { echo "ошибка прогона $1:"; tail -20 "$1.log"; exit 1; }
}
getk() { grep -E "^$2=" "$1/summary.txt" | head -1 | cut -d= -f2; }

echo "=== saw_test: N=$N, n_hyst_pr=$NHYST, NPER=$NPER, REC=$REC, AMP(sine)=$AMP, src_edge=$EDGE -> $OUT"
echo "--- калибровка P_src (по $CAL периодов, запись со $((CAL / 2)))"
run "$OUT/cal_sine" sine "$AMP" "$CAL" $((CAL / 2))
P0=$(getk "$OUT/cal_sine" P_src_avg)
echo "    sine: amp=$AMP  P_src=$P0"
AMP_saw=$AMP; AMP_saw_rev=$AMP
for wf in saw saw_rev; do
    a=$AMP
    for it in $(seq 1 "$CAL_IT"); do
        run "$OUT/cal_${wf}_$it" $wf "$a" "$CAL" $((CAL / 2))
        P=$(getk "$OUT/cal_${wf}_$it" P_src_avg)
        an=$(python3 -c "import math; print(repr($a*math.sqrt(abs($P0)/abs($P))))")
        echo "    $wf: итерация $it: amp=$a  P_src=$P  -> amp=$an"
        a=$an
    done
    eval "AMP_$wf=$a"
done

echo "--- полные прогоны ($NPER периодов, запись с $REC)"
for wf in sine saw saw_rev; do
    eval "a=\$AMP_$wf"
    echo "    $wf: amp=$a"
    run "$OUT/$wf" $wf "$a" "$NPER" "$REC"
done

python3 - "$OUT" <<'PY'
import math, os, sys
out = sys.argv[1]
C = 2.99792458e10

def summ(d):
    r = {}
    for l in open(os.path.join(d, 'summary.txt')):
        if '=' in l and not l.startswith('#'):
            k, v = l.strip().split('=', 1)
            try: r[k] = float(v)
            except ValueError: r[k] = v
    return r

def gmax(d):   # max|G_gap| по периодам -> граница |D_T| <= 2 max|G| / tau_win для ограниченного поля
    m = 0.0
    with open(os.path.join(d, 'periods.csv')) as f:
        h = f.readline().strip().split(','); k = h.index('G_gap')
        for l in f:
            v = float(l.split(',')[k]); m = max(m, abs(v)) if math.isfinite(v) else m
    return m

rows = []
for wf in ('sine', 'saw', 'saw_rev'):
    s = summ(os.path.join(out, wf))
    tau = s['n_window'] * s['dt']
    bound = 2 * gmax(os.path.join(out, wf)) / tau
    rows.append((wf, s, bound))
hdr = ('форма', 'amp', 'P_src', 'P_diss', 'P_num', 'dTxx(стар.)', 'D_T', 'D_g', 'R', '|R|/|D_T|', '|R|/масшт.',
       'dTxx-D_T', '2max|G|/tau', 'Н/кВт(dTxx)', 'Н/кВт(D_T)')
lines = ['  '.join(f'{h:>12s}' for h in hdr)]
for wf, s, b in rows:
    v = (s['amp'], s['P_src_avg'], s['Pdiss_avg'], s['P_num_residual'], s['dTxx_avg'], s['D_T_avg'], s['D_g_avg'],
         s['R_gap_avg'], s['R_over_D_T'], s['R_over_scale'], s['dTxx_minus_D_T'], b, s['force_per_kW_src_c'],
         s['D_T_force_per_kW_src_c'])
    lines.append(f'{wf:>12s}  ' + '  '.join(f'{x:12.4e}' for x in v))
S = {wf: s for wf, s, _ in rows}; B = {wf: b for wf, _, b in rows}
dT = {wf: S[wf]['D_T_avg'] for wf in S}
lines.append('')
lines.append('Н/кВт = 1e5*F/(c*P_src), c = 2.99792458e10 см/с (не зависит от length_unit_cm; force_per_kW* в summary '
             'верны лишь при time_unit_s = 1/c).')
lines.append(f'P_src(saw)/P_src(sine) = {S["saw"]["P_src_avg"] / S["sine"]["P_src_avg"]:.4f}, '
             f'P_src(saw_rev)/P_src(sine) = {S["saw_rev"]["P_src_avg"] / S["sine"]["P_src_avg"]:.4f}')
rmax = max(S[w]['R_over_scale'] for w in S)
c1 = rmax < 1e-10
c2 = dT['saw'] * dT['saw_rev'] < 0
c3 = abs(dT['sine']) < 0.1 * min(abs(dT['saw']), abs(dT['saw_rev']))
c4 = all(abs(dT[w]) > 3 * B[w] for w in ('saw', 'saw_rev'))
lines.append('Критерии (README §12.7):')
lines.append(f'  1) тождество выполнено, |R|/масштаб < 1e-10: {c1} (max {rmax:.1e}) -- R только округление;')
lines.append(f'  2) смена знака D_T при saw <-> saw_rev: {c2} (D_T: {dT["saw"]:.3e} / {dT["saw_rev"]:.3e});')
lines.append(f'  3) |D_T(sine)| << |D_T(saw)|: {c3} (D_T(sine) = {dT["sine"]:.3e});')
lines.append(f'  4) |D_T| выше границы ограниченного поля 3*2max|G|/tau (D_T = -[G]/tau): {c4} '
             f'(границы {B["saw"]:.2e}, {B["saw_rev"]:.2e}).')
lines.append('  Сигнал-кандидат = 1 и 2 и 3 и 4 и сходимость по N, n_newton: ' + ('ДА' if (c1 and c2 and c3 and c4) else 'НЕТ'))
lines.append('  Замечание: saw_rev(phi) = saw(-phi) = -saw(phi) (пила нечётна), а T_xx квадратична по полям: при '
             'симметричной (нечётной) петле феррита ожидается D_T(saw_rev) = D_T(saw), а не смена знака. '
             'Форма без такой симметрии: src_waveform=harm2 с src_time_reverse=0/1.')
txt = '\n'.join(lines)
print(txt)
open(os.path.join(out, 'saw_table.txt'), 'w').write(txt + '\n')
print('\nтаблица: ' + os.path.join(out, 'saw_table.txt'))
PY
