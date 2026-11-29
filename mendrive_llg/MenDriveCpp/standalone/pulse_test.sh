#!/usr/bin/env bash
# pulse_test.sh -- PULSE/GAP: режим накачка -> затухание, «сумма толчков за цикл» и её сходимость по N
# (README §12.4, §12.7). Для каждого N -- прогон examples/pulse_cycle.cfg, затем сводная таблица по
# pulses.csv / summary.txt.
#
#   ./docker/run.sh bash pulse_test.sh                               # N = 80 160 320
#   ./docker/run.sh env NS="80 160" NHYST=201 bash pulse_test.sh     # быстрый вариант
#   ./docker/run.sh env WF=saw bash pulse_test.sh                    # другая форма сигнала
#
# Переменные: NS ("80 160 320"), NHYST (2001), THREADS (4), AMP (5), WF (sine), ON (30), OFF (30), CYC (3),
#             EDGE_P (2), OUT (out/pulse_test), EXTRA ("key=val ...").
set -e
cd "$(dirname "$0")"
[ -x ./mendrive ] || make mendrive

CFG=examples/pulse_cycle.cfg
NS=${NS:-"80 160 320"}; NHYST=${NHYST:-2001}; THREADS=${THREADS:-4}; AMP=${AMP:-5}; WF=${WF:-sine}
ON=${ON:-30}; OFF=${OFF:-30}; CYC=${CYC:-3}; EDGE_P=${EDGE_P:-2}; OUT=${OUT:-out/pulse_test}; EXTRA=${EXTRA:-}
NPER=$(python3 -c "print($CYC*($ON+$OFF))")
mkdir -p "$OUT"
echo "=== pulse_test: N in {$NS}, $CYC циклов x ($ON накачка + $OFF затухание) периодов, src_waveform=$WF, amp=$AMP"
for N in $NS; do
    d="$OUT/N$N"
    echo "--- N=$N -> $d"
    ./mendrive -c $CFG N=$N n_hyst_pr=$NHYST threads=$THREADS amp=$AMP src_waveform=$WF \
        src_cycles=$CYC src_on_periods=$ON src_off_periods=$OFF src_pulse_edge=$EDGE_P \
        n_periods_total=$NPER out_dir=$d $EXTRA > "$d.log" 2>&1 || { echo "ошибка:"; tail -20 "$d.log"; exit 1; }
done

python3 - "$OUT" $NS <<'PY'
import math, os, sys
out, Ns = sys.argv[1], [int(x) for x in sys.argv[2:]]

def summ(d):
    r = {}
    for l in open(os.path.join(d, 'summary.txt')):
        if '=' in l and not l.startswith('#'):
            k, v = l.strip().split('=', 1)
            try: r[k] = float(v)
            except ValueError: r[k] = v
    return r

def pulses(d):
    with open(os.path.join(d, 'pulses.csv')) as f:
        h = f.readline().strip().split(',')
        rows = [dict(zip(h, map(float, l.strip().split(',')))) for l in f if l.strip()]
    return rows

lines = []
lines.append('По циклам (impulse = int(T^Y(a)-T^Y(-a))dt -- импульс, переданный стенкам из зазора за цикл;')
lines.append('dG = G(конец) - G(начало); R = impulse + dG -- невязка тождества; impulse_old -- по старому Txx_at):')
hdr = ('N', 'цикл', 'impulse', 'impulse_old', 'dG', 'R/масшт.', 'E_src', 'W_конец/W_max', 'Н*с/кДж')
lines.append('  '.join(f'{h:>12s}' for h in hdr))
S = {}
for N in Ns:
    d = os.path.join(out, f'N{N}')
    S[N] = summ(d); P = pulses(d)
    wmax = max(r['W_field_end'] for r in P) or 1.0
    for r in P:
        lines.append(f'{N:12d}  {int(r["cycle"]):12d}  ' + '  '.join(f'{x:12.4e}' for x in (
            r['impulse'], r['impulse_old'], r['dG'], r['R_rel'], r['E_src'], r['W_field_end'] / wmax, r['N_s_per_kJ'])))
lines.append('')
lines.append('Средние по циклам накачки («сумма толчков за цикл»):')
hdr = ('N', 'impulse', 'impulse_old', 'dG', 'R', 'R_rel_max', 'E_src', 'Н*с/кДж', 'Н*с/кДж(old)')
lines.append('  '.join(f'{h:>12s}' for h in hdr))
for N in Ns:
    s = S[N]
    lines.append(f'{N:12d}  ' + '  '.join(f'{x:12.4e}' for x in (
        s['pulse_impulse_mean'], s['pulse_impulse_old_mean'], s['pulse_dG_mean'], s['pulse_R_mean'],
        s['pulse_R_rel_max'], s['pulse_E_src_mean'], s['pulse_N_s_per_kJ'], s['pulse_N_s_per_kJ_old'])))
lines.append('')
lines.append('Сходимость по N (порядок p = log2(|I(N)|/|I(2N)|)):')
for key, name in (('pulse_impulse_mean', 'impulse (точное T^Y)'), ('pulse_impulse_old_mean', 'impulse_old (Txx_at)')):
    for a, b in zip(Ns, Ns[1:]):
        x, y = S[a][key], S[b][key]
        p = math.log(abs(x) / abs(y)) / math.log(b / a) if x and y else float('nan')
        lines.append(f'  {name:22s}: N={a}->{b}: {x:.4e} -> {y:.4e}, p = {p:.2f}')
lines.append('')
lines.append('Интерпретация (README §12.4): impulse = -dG ТОЧНО (R ~ округление). Если к концу паузы поле в зазоре')
lines.append('затухло (W_конец/W_max -> 0, G -> 0), то сумма толчков за цикл -> 0 независимо от нелинейности феррита.')
lines.append('Ненулевой impulse_old при impulse ~ 0 -- погрешность старой оценки Txx_at (O(dx^2), сдвиг dt/2).')
txt = '\n'.join(lines)
print(txt)
open(os.path.join(out, 'pulse_table.txt'), 'w').write(txt + '\n')
print('\nтаблица: ' + os.path.join(out, 'pulse_table.txt'))
PY
