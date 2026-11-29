#!/usr/bin/env bash
# hyst2d_test.sh -- проверка силы пользователя (32.1*) при сильном гистерезисе, модель Preisach2D.
#
# Что делает (README §12-13):
#   1) Preisach2D, magnetic_right, amp in {5, 30}, n_grid in {41, 81} (сходимость по сетке Прейзаха),
#      n_newton=20, period_sync=1 (нет алиасинга 2w0), ramp cos2, user_force=1, gap_diag=1, gap_fit_slow=1;
#   2) для каждой amp -- эталон Linear (та же amp) и Linear с sigma_m_leak, подобранной под тот же P_diss
#      (одна секущая итерация) -- чтобы отделить "гистерезис" от "просто потерь";
#   3) сводная таблица (та же, что в user_force_test.sh) + проверки критерия кандидата.
#
# Запуск:
#   ./docker/run.sh bash hyst2d_test.sh                          # всё (часы)
#   ./docker/run.sh env QUICK=1 bash hyst2d_test.sh              # пробный: N=80, 300 периодов (минуты-десятки минут)
#   ./docker/run.sh env AMPS="30" GRIDS="81" bash hyst2d_test.sh # только максимальный гистерезис
#   ./docker/run.sh env JM_SIGN=-1 OUT=out/hyst2d_jm_plus bash hyst2d_test.sh   # знак «+» при j_m x D
#   ./docker/run.sh env TABLE_ONLY=1 bash hyst2d_test.sh         # только таблица по готовым out/
#   nohup ./docker/run.sh bash hyst2d_test.sh > hyst2d.log 2>&1 &   # в фоне; прерванные прогоны: RESUME=1
#
# Переменные: AMPS ("5 30"), GRIDS ("41 81"), N (160), NN (20), NPER (3000), REC (500), THREADS (6),
#             JM_SIGN (1), RAMP_P (5), OUT (out/hyst2d_test), SKIP_LIN, RESUME, QUICK, TABLE_ONLY, EXTRA.
set -e
cd "$(dirname "$0")"
[ -x ./mendrive ] || make mendrive

CFG=examples/preisach2d_magnetic.cfg
AMPS=${AMPS:-"5 30"}; GRIDS=${GRIDS:-"41 81"}; N=${N:-160}; NN=${NN:-20}
NPER=${NPER:-3000}; REC=${REC:-500}; THREADS=${THREADS:-6}; JM_SIGN=${JM_SIGN:-1}; RAMP_P=${RAMP_P:-5}
OUT=${OUT:-out/hyst2d_test}; EXTRA=${EXTRA:-}
if [ -n "$QUICK" ]; then N=80; NPER=300; REC=100; GRIDS=${GRIDS_QUICK:-"21 41"}; OUT=${OUT}_quick; fi
mkdir -p "$OUT"

COMMON="omega0=3 ramp_shape=cos2 ramp_periods=$RAMP_P period_sync=1 user_force=1 user_force_jm_sign=$JM_SIGN \
user_force_include_jump=0 user_force_jump_tensor=EH gap_diag=1 gap_fit_slow=1 \
ts_every=0 fft_bins=0 fields_snap_phases= fields_harm= threads=$THREADS N=$N n_newton=$NN \
n_periods_total=$NPER record_from_period=$REC checkpoint_every_periods=100"

run() {   # run <dir> <args...>
    local d="$1"; shift
    if [ -f "$d/summary.txt" ]; then echo "--- $d (уже есть, пропуск)"; return; fi
    local R=""; [ -n "$RESUME" ] && [ -f "$d/checkpoint.bin" ] && R="--resume"
    echo "--- $d   $(date '+%F %T')"
    ./mendrive -c $CFG $COMMON "$@" out_dir="$d" $EXTRA $R > "$d.log" 2>&1 || { echo "ошибка:"; tail -20 "$d.log"; exit 1; }
    grep -E '^\[main\] (FIT|USERFORCE|GAP|Итого)' "$d.log" || true
}
getv() { grep -E "^$2=" "$1/summary.txt" | head -1 | cut -d= -f2; }

if [ -z "$TABLE_ONLY" ]; then
    echo "=== Preisach2D: amp in {$AMPS}, n_grid in {$GRIDS}, N=$N, n_newton=$NN, $NPER периодов (запись с $REC)"
    for A in $AMPS; do for G in $GRIDS; do
        run "$OUT/p2d_A${A}_g${G}" ferrite_model=Preisach2D pr2d_algo=rows n_grid=$G amp=$A
    done; done

    if [ -z "$SKIP_LIN" ]; then
        GREF=$(echo $GRIDS | awk '{print $NF}')            # эталон потерь -- самая мелкая сетка Прейзаха
        for A in $AMPS; do
            run "$OUT/lin_A${A}" ferrite_model=Linear amp=$A
            # подбор sigma_m_leak под P_diss гистерезисного прогона (P_diss ~ линейно по sigma_m при малых потерях)
            PD=$(getv "$OUT/p2d_A${A}_g${GREF}" Pdiss_avg); PL=$(getv "$OUT/lin_A${A}" Pdiss_avg)
            SM0=$(grep -E '^sigma_m_leak *=' $CFG | head -1 | sed 's/.*= *//; s/ .*//')
            SM=$(python3 -c "print(f'{${SM0}*${PD}/${PL}:.6g}')")
            echo "    эквивалентный Linear: sigma_m_leak = $SM0 * $PD / $PL = $SM"
            run "$OUT/lineq_A${A}" ferrite_model=Linear amp=$A sigma_m_leak=$SM
        done
    fi
fi

# --- сводная таблица (общая с user_force_test.sh) + проверки критерия
TABLE_ONLY=1 OUT="$OUT" bash user_force_test.sh | tee "$OUT/hyst2d_table.txt"

python3 - "$OUT" <<'PY' | tee -a "$OUT/hyst2d_table.txt"
import glob, os, sys, math
out = sys.argv[1]
def S(d):
    p = os.path.join(d, 'summary.txt'); r = {}
    if not os.path.exists(p): return None
    for l in open(p, encoding='utf-8'):
        if '=' in l and not l.startswith('#'):
            k, v = l.strip().split('=', 1)
            try: r[k] = float(v)
            except ValueError: pass
    return r
nan = float('nan')
def ratio(s):   # F_user_sum/P_src и ошибка
    if not s: return nan, nan
    P = s.get('P_src_avg', nan)
    return s.get('F_user_sum_const', nan)/P, s.get('F_user_sum_const_err', nan)/P
print('\n=== Критерий кандидата (README §13): F_user_sum/P_src -- Preisach2D против эквивалентного Linear')
print(f"{'прогон':>16s} {'гист.доля':>10s} {'P_num/Psrc':>11s} {'Fu/P':>12s} {'+-':>10s} {'D_const/P':>11s}")
rows = {}
for d in sorted(glob.glob(os.path.join(out, '*'))):
    s = S(d)
    if s is None: continue
    n = os.path.basename(d); r, e = ratio(s); rows[n] = (s, r, e)
    P = s.get('P_src_avg', nan)
    print(f"{n:>16s} {s.get('hyst_fraction', nan):10.3e} {s.get('P_num_over_P_src', nan):11.3e} {r:12.4e} {e:10.2e} "
          f"{s.get('D_const', nan)/P:11.3e}")
print()
amps = sorted({n.split('_')[1][1:] for n in rows if n.startswith('p2d_')}, key=float)
for A in amps:
    g = sorted([n for n in rows if n.startswith(f'p2d_A{A}_')], key=lambda n: int(n.split('_g')[1]))
    if not g: continue
    s, r, e = rows[g[-1]]
    hf, pn = s.get('hyst_fraction', nan), s.get('P_num_over_P_src', nan)
    msgs = []
    if len(g) > 1:
        r0, e0 = rows[g[-2]][1], rows[g[-2]][2]
        msgs.append(f"сходимость по n_grid: |Δ|={abs(r-r0):.2e} vs err={max(e,e0):.2e} -> {'OK' if abs(r-r0) < 3*max(e,e0)+0.05*abs(r) else 'НЕТ'}")
    msgs.append(f"значимость |Fu/P|/err = {abs(r)/e if e > 0 else nan:.1f} -> {'OK' if e > 0 and abs(r) > 5*e else 'НЕТ'}")
    msgs.append(f"P_num/P_src={pn:.2e} << гист.доля={hf:.2e} -> {'OK' if pn < 0.2*hf else 'НЕТ (увеличить n_newton/N)'}")
    if f'lineq_A{A}' in rows:
        rl, el = rows[f'lineq_A{A}'][1], rows[f'lineq_A{A}'][2]
        msgs.append(f"отличие от экв. Linear: Fu/P(P2D)-Fu/P(Lin)={r-rl:.3e} (err {math.hypot(e, el):.2e}) -> "
                    f"{'ЕСТЬ' if abs(r-rl) > 5*math.hypot(e, el) else 'нет'}")
    print(f"amp={A} ({g[-1]}): " + '; '.join(msgs))
if len(amps) >= 2:
    lo = sorted([n for n in rows if n.startswith(f'p2d_A{amps[0]}_')])[-1]
    hi = sorted([n for n in rows if n.startswith(f'p2d_A{amps[-1]}_')])[-1]
    (slo, rlo, _), (shi, rhi, _) = rows[lo], rows[hi]
    print(f"рост с долей гистерезиса: гист.доля {slo.get('hyst_fraction',nan):.2e} -> {shi.get('hyst_fraction',nan):.2e}, "
          f"Fu/P {rlo:.3e} -> {rhi:.3e}")
print("\nКандидат на эффект, только если для amp max выполнены ВСЕ: сходимость, значимость, P_num<<гист.доля, "
      "отличие от экв. Linear ЕСТЬ, и Fu/P растёт с долей гистерезиса. D_const/P должен быть ~0 (проверка схемы).")
PY
