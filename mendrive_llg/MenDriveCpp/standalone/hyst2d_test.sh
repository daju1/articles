#!/usr/bin/env bash
# hyst2d_test.sh -- проверка силы пользователя (32.1*) при сильном гистерезисе, модель Preisach2D.
#
# Что делает (README §12-14):
#   1) Preisach2D, magnetic_right, amp in {5, 30}, n_grid in {41, 81} (сходимость по сетке Прейзаха),
#      решатели preisach_solver in {$SOLVERS} (по умолчанию exact -- FIX-HC2, README §14.5: точный корень неявного шага,
#      P_num = 0; cpp -- прежний, P_num/P_{H dM/dt} ~ 0.8-0.95), n_newton=20, period_sync=1, ramp cos2, user_force=1,
#      gap_diag=1, gap_fit_slow=1;
#   2) для каждой amp -- эталон Linear (mu = 1, та же amp) и эквивалентный Linear (тот же P_diss):
#      если для (N, amp, n_grid, решатель) есть mu_eff, sigma_eq из numpy-эталона (REPORT_hysteresis_check, раздел
#      Preisach2D) -- они; иначе, как раньше, mu = 1 и sigma_m_leak, пересчитанная по P_diss (одна секущая итерация);
#   3) сводная таблица (та же, что в user_force_test.sh) + проверки критерия кандидата; для exact -- P_num/P_src < 1e-8;
#      при SOLVERS="cpp exact" -- сравнение cpp и exact на одинаковых (amp, n_grid).
#
# Запуск:
#   ./docker/run.sh bash hyst2d_test.sh                          # всё (часы)
#   ./docker/run.sh env QUICK=1 bash hyst2d_test.sh              # пробный: N=80, 300 периодов, n_grid 21 и 41 (минуты-десятки минут)
#   ./docker/run.sh env QUICK=1 SOLVERS="cpp exact" bash hyst2d_test.sh   # сравнение прежнего и исправленного решателя
#   ./docker/run.sh env AMPS="30" GRIDS="81" bash hyst2d_test.sh # только максимальный гистерезис
#   ./docker/run.sh env JM_SIGN=-1 OUT=out/hyst2d_jm_plus bash hyst2d_test.sh   # знак «+» при j_m x D
#   ./docker/run.sh env TABLE_ONLY=1 bash hyst2d_test.sh         # только таблица по готовым out/
#   nohup ./docker/run.sh bash hyst2d_test.sh > hyst2d.log 2>&1 &   # в фоне; прерванные прогоны: RESUME=1
#
# Переменные: AMPS ("5 30"), GRIDS ("41 81"), N (160), NN (20), NPER (3000), REC (500), THREADS (6),
#             SOLVER (exact), SOLVERS ("$SOLVER"), JM_SIGN (1), RAMP_P (5), OUT (out/hyst2d_test), SKIP_LIN, RESUME,
#             QUICK, TABLE_ONLY, EXTRA.
# Каталоги: p2d_<solver>_A<amp>_g<n_grid>, lin_A<amp> (mu=1), lineq_<solver>_A<amp> (эквивалентный Linear).
set -e
cd "$(dirname "$0")"
[ -x ./mendrive ] || [ -n "$TABLE_ONLY" ] || make mendrive

CFG=examples/preisach2d_magnetic.cfg
AMPS=${AMPS:-"5 30"}; GRIDS=${GRIDS:-"41 81"}; N=${N:-160}; NN=${NN:-20}
NPER=${NPER:-3000}; REC=${REC:-500}; THREADS=${THREADS:-6}; JM_SIGN=${JM_SIGN:-1}; RAMP_P=${RAMP_P:-5}
SOLVER=${SOLVER:-exact}; SOLVERS=${SOLVERS:-$SOLVER}     # FIX-HC2: решатель неявного шага Preisach2D
OUT=${OUT:-out/hyst2d_test}; EXTRA=${EXTRA:-}
if [ -n "$QUICK" ]; then N=80; NPER=300; REC=100; GRIDS=${GRIDS_QUICK:-"21 41"}; OUT=${OUT}_quick; fi
mkdir -p "$OUT"

COMMON="omega0=3 ramp_shape=cos2 ramp_periods=$RAMP_P period_sync=1 user_force=1 user_force_jm_sign=$JM_SIGN \
user_force_include_jump=0 user_force_jump_tensor=EH gap_diag=1 gap_fit_slow=1 \
ts_every=0 fft_bins=0 fields_snap_phases= fields_harm= threads=$THREADS N=$N n_newton=$NN \
n_periods_total=$NPER record_from_period=$REC checkpoint_every_periods=100 preisach_solver=$SOLVER"

# FIX-HC2: эквивалентный Linear из numpy-эталона (preisach_ref.Preisach2DFast + hyst_run/hyst_analysis, tmp_hyst/p2d_lin.json):
# mu_eff = 1 + 4 pi <Re chi>_|H1|^2, sigma_eq -- тот же P_diss (отн. <= 7e-7) при N=80, 150 периодов окна. Ключ: <N>_<amp>_<n_grid>_<solver>.
declare -A MU SIG
MU[80_5_21_exact]=1.064176;  SIG[80_5_21_exact]=3.018063
MU[80_5_41_exact]=1.055503;  SIG[80_5_41_exact]=3.012135
MU[80_5_81_exact]=1.054396;  SIG[80_5_81_exact]=3.011458
MU[80_30_21_exact]=5.405771; SIG[80_30_21_exact]=4.068503
MU[80_30_41_exact]=5.400203; SIG[80_30_41_exact]=4.066663
MU[80_30_81_exact]=5.402658; SIG[80_30_81_exact]=4.066220

run() {   # run <dir> <args...>
    local d="$1"; shift
    if [ -f "$d/summary.txt" ]; then echo "--- $d (уже есть, пропуск)"; return; fi
    local R=""; [ -n "$RESUME" ] && [ -f "$d/checkpoint.bin" ] && R="--resume"
    echo "--- $d   $(date '+%F %T')"
    ./mendrive -c $CFG $COMMON "$@" out_dir="$d" $EXTRA $R > "$d.log" 2>&1 || { echo "ошибка:"; tail -20 "$d.log"; exit 1; }
    grep -E '^\[main\] (FIT|USERFORCE|GAP|Итого|баланс)' "$d.log" || true
}
getv() { grep -E "^$2=" "$1/summary.txt" | head -1 | cut -d= -f2; }

if [ -z "$TABLE_ONLY" ]; then
    echo "=== Preisach2D: amp in {$AMPS}, n_grid in {$GRIDS}, решатели {$SOLVERS}, N=$N, n_newton=$NN, $NPER периодов (запись с $REC)"
    for SV in $SOLVERS; do for A in $AMPS; do for G in $GRIDS; do
        run "$OUT/p2d_${SV}_A${A}_g${G}" ferrite_model=Preisach2D pr2d_algo=rows n_grid=$G amp=$A preisach_solver=$SV
    done; done; done

    if [ -z "$SKIP_LIN" ]; then
        GREF=$(echo $GRIDS | awk '{print $NF}')            # эталон потерь -- самая мелкая сетка Прейзаха
        for A in $AMPS; do
            run "$OUT/lin_A${A}" ferrite_model=Linear amp=$A
            for SV in $SOLVERS; do
                k="${N}_${A}_${GREF}_${SV}"
                if [ -n "${MU[$k]}" ]; then
                    echo "    эквивалентный Linear ($k, numpy): mu_eff = ${MU[$k]}, sigma_eq = ${SIG[$k]}"
                    run "$OUT/lineq_${SV}_A${A}" ferrite_model=Linear amp=$A mu_zz_lin=${MU[$k]} mu_yy_lin=${MU[$k]} \
                        sigma_m_leak=${SIG[$k]}
                else
                    # подбор sigma_m_leak под P_diss гистерезисного прогона (mu = 1; P_diss ~ линейно по sigma_m при малых потерях)
                    PD=$(getv "$OUT/p2d_${SV}_A${A}_g${GREF}" Pdiss_avg); PL=$(getv "$OUT/lin_A${A}" Pdiss_avg)
                    SM0=$(grep -E '^sigma_m_leak *=' $CFG | head -1 | sed 's/.*= *//; s/ .*//')
                    SM=$(python3 -c "print(f'{${SM0}*${PD}/${PL}:.6g}')")
                    echo "    эквивалентный Linear ($k нет в таблице numpy): mu = 1, sigma_m_leak = $SM0 * $PD / $PL = $SM"
                    run "$OUT/lineq_${SV}_A${A}" ferrite_model=Linear amp=$A sigma_m_leak=$SM
                fi
            done
        done
    fi
fi

# --- сводная таблица (общая с user_force_test.sh) + проверки критерия
TABLE_ONLY=1 OUT="$OUT" bash user_force_test.sh | tee "$OUT/hyst2d_table.txt"

python3 - "$OUT" <<'PY' | tee -a "$OUT/hyst2d_table.txt"
import glob, os, re, sys, math
out = sys.argv[1]
nan = float('nan')
def kv(p, num=True):
    r = {}
    if not os.path.exists(p): return None
    for l in open(p, encoding='utf-8'):
        if '=' in l and not l.startswith('#'):
            k, v = l.strip().split('=', 1)
            if not num: r[k] = v; continue
            try: r[k] = float(v)
            except ValueError: pass
    return r
NEED = ('F_user_sum_const', 'F_user_sum_const_err', 'hyst_fraction', 'P_num_over_P_src', 'D_const', 'P_src_avg', 'Pdiss_avg')
def ratio(s):   # F_user_sum/P_src и ошибка
    if not s: return nan, nan
    P = s.get('P_src_avg', nan)
    return s.get('F_user_sum_const', nan) / P, s.get('F_user_sum_const_err', nan) / P
print('\n=== Критерий кандидата (README §13.6, §14.5): F_user_sum/P_src -- Preisach2D против эквивалентного Linear')
print(f"{'прогон':>22s} {'решатель':>8s} {'гист.доля':>10s} {'P_num/Psrc':>11s} {'Fu/P':>12s} {'+-':>10s} {'D_const/P':>11s}")
rows = {}
for d in sorted(glob.glob(os.path.join(out, '*'))):
    s = kv(os.path.join(d, 'summary.txt'))
    if s is None: continue
    c = kv(os.path.join(d, 'config_used.txt'), num=False) or {}
    n = os.path.basename(d)
    miss = [k for k in NEED if k not in s]
    if miss and not n.startswith('lin'): print(f'   ВНИМАНИЕ: {n}: в summary.txt нет ключей {miss} (нужны user_force=1, gap_diag=1, gap_fit_slow=1)')
    sv = c.get('preisach_solver', 'cpp')
    m = re.match(r'^p2d_(?:(cpp|exact)_)?A([0-9.]+)_g(\d+)$', n)
    if m and m.group(1): sv = m.group(1)
    r, e = ratio(s); rows[n] = dict(s=s, c=c, r=r, e=e, sv=sv, m=m)
    P = s.get('P_src_avg', nan)
    print(f"{n:>22s} {sv if m else '-':>8s} {s.get('hyst_fraction', nan):10.3e} {s.get('P_num_over_P_src', nan):11.3e} {r:12.4e} "
          f"{e:10.2e} {s.get('D_const', nan) / P:11.3e}")
print()
p2d = {n: v for n, v in rows.items() if v['m']}
groups = sorted({(v['sv'], v['m'].group(2)) for v in p2d.values()}, key=lambda t: (t[0], float(t[1])))
last = {}
for sv, A in groups:
    g = sorted([n for n, v in p2d.items() if v['sv'] == sv and v['m'].group(2) == A], key=lambda n: int(p2d[n]['m'].group(3)))
    v = p2d[g[-1]]; s, r, e = v['s'], v['r'], v['e']; last[(sv, A)] = g[-1]
    hf, pn = s.get('hyst_fraction', nan), s.get('P_num_over_P_src', nan)
    msgs = []
    if len(g) > 1:
        r0, e0 = p2d[g[-2]]['r'], p2d[g[-2]]['e']
        msgs.append(f"сходимость по n_grid ({p2d[g[-2]]['m'].group(3)}->{v['m'].group(3)}): |Δ|={abs(r - r0):.2e} vs err={max(e, e0):.2e} -> "
                    f"{'OK' if abs(r - r0) < 3 * max(e, e0) + 0.05 * abs(r) else 'НЕТ'}")
    msgs.append(f"значимость |Fu/P|/err = {abs(r) / e if e > 0 else nan:.1f} -> {'OK' if e > 0 and abs(r) > 5 * e else 'НЕТ'}")
    if sv == 'exact':   # FIX-HC2: точный корень -> численного источника нет
        bad = [n for n in g if not (abs(p2d[n]['s'].get('P_num_over_P_src', nan)) < 1e-8)]
        msgs.append(f"exact: P_num/P_src < 1e-8 во всех n_grid -> {'OK' if not bad else 'НЕТ (ошибка exact: ' + ', '.join(bad) + ')'}")
    else:
        msgs.append(f"P_num/P_src={pn:.2e} << гист.доля={hf:.2e} -> {'OK' if pn < 0.2 * hf else 'НЕТ (решатель cpp: невязка неявного шага, см. README §14)'}")
    for ln in (f'lineq_{sv}_A{A}', f'lineq_A{A}'):
        if ln in rows:
            rl, el = rows[ln]['r'], rows[ln]['e']
            msgs.append(f"отличие от экв. Linear ({ln}): Fu/P(P2D)-Fu/P(Lin)={r - rl:.3e} (err {math.hypot(e, el):.2e}), "
                        f"/гист.доля = {(r - rl) / hf if hf else nan:.3f} -> {'ЕСТЬ' if abs(r - rl) > 5 * math.hypot(e, el) else 'нет'}")
            break
    print(f"[{sv}] amp={A} ({g[-1]}): " + '; '.join(msgs))
for sv in sorted({t[0] for t in groups}):
    amps = sorted([A for s_, A in groups if s_ == sv], key=float)
    if len(amps) >= 2:
        lo, hi = p2d[last[(sv, amps[0])]], p2d[last[(sv, amps[-1])]]
        print(f"[{sv}] рост с долей гистерезиса: гист.доля {lo['s'].get('hyst_fraction', nan):.2e} -> {hi['s'].get('hyst_fraction', nan):.2e}, "
              f"Fu/P {lo['r']:.3e} -> {hi['r']:.3e}")
        # FIX-HC2: «тяга от гистерезиса» -- это dF = Fu/P(P2D) - Fu/P(экв. Linear); она должна расти с долей и не менять знак
        dl = []
        for A in (amps[0], amps[-1]):
            ln = next((x for x in (f'lineq_{sv}_A{A}', f'lineq_A{A}') if x in rows), None)
            v = p2d[last[(sv, A)]]
            if ln: dl.append((A, v['r'] - rows[ln]['r'], v['s'].get('hyst_fraction', nan)))
        if len(dl) == 2:
            (a0, d0, h0), (a1, d1, h1) = dl
            mono = d0 * d1 > 0 and abs(d1) > abs(d0)
            print(f"[{sv}] dF/P (P2D - экв. Linear): amp={a0} {d0:.3e} (/доля {d0 / h0 if h0 else nan:.3f}), amp={a1} {d1:.3e} "
                  f"(/доля {d1 / h1 if h1 else nan:.3f}) -> {'монотонно, знак тот же' if mono else 'знак/рост НЕ согласованы: монотонной зависимости «тяга ~ гистерезис» нет'}")
# FIX-HC2: cpp против exact на одинаковых (amp, n_grid)
pairs = sorted({(v['m'].group(2), v['m'].group(3)) for v in p2d.values()}, key=lambda t: (float(t[0]), int(t[1])))
hdr = False
for A, G in pairs:
    a = [v for v in p2d.values() if v['sv'] == 'cpp' and v['m'].group(2) == A and v['m'].group(3) == G]
    b = [v for v in p2d.values() if v['sv'] == 'exact' and v['m'].group(2) == A and v['m'].group(3) == G]
    if a and b:
        if not hdr: print('\ncpp против exact (FIX-HC2): у cpp P_num -- фиктивный магнитный ток невязки, у exact P_num = 0'); hdr = True
        a, b = a[0], b[0]
        pa, ha = a['s'].get('P_num_over_P_src', nan), a['s'].get('hyst_fraction', nan)
        print(f"  amp={A} n_grid={G}: Fu/P cpp {a['r']:.4e}, exact {b['r']:.4e}, (cpp-exact)/|exact| = {(a['r'] - b['r']) / abs(b['r']):.2e}; "
              f"P_num/P_src cpp {pa:.3e} (P_num/P_HdM = {pa / ha if ha else nan:.3f}), exact {b['s'].get('P_num_over_P_src', nan):.1e}")
print("\nКандидат на эффект, только если для amp max выполнены ВСЕ: сходимость, значимость, P_num<<гист.доля (exact: P_num/P_src<1e-8), "
      "отличие от экв. Linear ЕСТЬ, и Fu/P растёт с долей гистерезиса. D_const/P должен быть ~0 (проверка схемы).")
PY
