// main.cpp -- автономная программа расчёта резонатора МенДрайв (без Python/ctypes/Jupyter).
//
// Порт логики main_cpp() / scan_resonance_cpp() / force_per_power() /
// check_energy_balance() / shoelace_area() из MenDriveCpp_run.ipynb и
// mendrive_ctypes.py. Ядро -- mendrive_core.cpp (включается целиком).
//
// Главные отличия от ноутбука (ради работы на ограниченном железе):
//   * результаты НЕ копятся в памяти: средние считаются на лету (суммы Кэхэна),
//     временной ряд пишется на диск потоково и с прореживанием;
//   * в памяти держится только последний период (для петли гистерезиса) и
//     аккумуляторы ДПФ на выбранных частотах (вместо полного FFT по 29 млн точек);
//   * периодические чекпойнты + продолжение прогона ключом --resume;
//   * прогресс в stdout; Ctrl+C / SIGTERM -> чекпойнт и аккуратный выход;
//   * многопоточность по ячейкам феррита (threads=K), детерминированная.
//
// Запуск:  ./mendrive [-c файл.cfg] [ключ=значение ...] [--resume]
//          ./mendrive --help        -- список всех параметров

#define MENDRIVE_NO_C_API
#include "mendrive_core.cpp"

#include <cerrno>
#include <cinttypes>
#include <complex>
#include <csignal>
#include <chrono>
#include <cstdlib>
#include <experimental/filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <sys/resource.h>

namespace fs = std::experimental::filesystem;

static volatile std::sig_atomic_t g_stop = 0;
static void on_signal(int) { g_stop = 1; }

static const double NaN = std::numeric_limits<double>::quiet_NaN();

// ============================================================================
// Параметры
// ============================================================================
// kind = 0: влияет на результат (при --resume обязан совпадать);
// kind = 1: служебный (можно менять между запусками);
// kind = 2: MODE: новый параметр, влияющий на результат; входит в подпись чекпойнта, только если
//           отличается от значения по умолчанию (старые чекпойнты продолжаются с --resume);
// kind = 3: FIELDS: экспорт полей (на динамику не влияет; своя подпись в checkpoint_fields.bin).
struct ParamDef { const char* key; const char* def; int kind; const char* help; };

static const ParamDef PARAMS[] = {
    // --- геометрия и сетка
    {"N",               "20",       0, "число ячеек сетки (в ноутбуке обычно 160)"},
    {"a",               "0.2",      0, "полуширина вакуумного промежутка"},
    {"h_l",             "0.2",      0, "толщина левой (проводящей) стенки"},
    {"h_r",             "0.2",      0, "толщина правой (ферритовой) стенки"},
    {"dt_frac",         "0.1",      0, "dt = dt_frac*dx"},
    // --- возбуждение и модель феррита
    {"excitation_mode", "magnetic_right", 0, "magnetic_right(=jm_z_right) | electric_left(=je_y_left) | je_z_left | jm_y_right | je_y_right | je_z_right | jm_z_left | jm_y_left (README §8)"},
    {"ferrite_model",   "Preisach2D", 0, "JA | LLG | Hybrid | Preisach | Preisach2D | Linear (B=mu*H, эталон для сверки)"},
    // --- MODE: поляризация и линейные параметры стенок (по умолчанию -- как в исходном ядре)
    {"polarization",    "auto",     2, "auto | TE (Ey,Hz) | TM (Ez,Hy) | both; auto = пара источника; LLG/Hybrid -> всегда both"},
    {"src_k_phase",     "0",        2, "Re K источника: j=amp*exp(-xi/skin_depth)*sin(w t - k*xi) (профиль exp(iK xi) ноутбука)"},
    {"src_sigma_fix",   "0",        2, "1 = je делится на (eps+2*pi*sigma*dt) (согласованная полунеявная схема; 0 = как в исходном ядре)"},
    {"eps_left",        "1",        2, "диэлектрическая проницаемость левой стенки"},
    {"eps_ferrite",     "1",        2, "диэлектрическая проницаемость феррита (в ноутбуках epsilon_r = 16)"},
    {"mu_yy_lin",       "1",        2, "mu для Hy в феррите (JA/Preisach/Preisach2D/Linear; в ноутбуках mu_r_yy)"},
    {"mu_zz_lin",       "1",        2, "mu для Hz в феррите (только Linear; в ноутбуках mu_r_zz)"},
    // --- WAVE/PULSE: форма сигнала источника и режим накачка -> затухание (README §12.3--12.4).
    //     Умолчания дают прежнюю формулу amp*ramp*sin(omega0 t) бит-в-бит.
    {"src_waveform",    "sine",     2, "sine | saw | saw_rev | square_asym | harm2 -- форма j(t) (README §12.3)"},
    {"src_norm",        "rms",      2, "rms: rms(w) = 1/sqrt(2) как у sin при той же amp | peak: max|w| = 1"},
    {"src_edge",        "0.05",     2, "ширина гладких фронтов (saw, square_asym), доля периода; 0 = разрыв"},
    {"src_duty",        "0.5",      2, "square_asym: доля периода с положительным уровнем (0..1)"},
    {"src_time_reverse","0",        2, "1 = обращение времени формы w(phi) -> w(-phi) (saw_rev = saw + обращение)"},
    {"src_h2",          "0.5",      2, "harm2: w = sin(phi) + src_h2*sin(2 phi + src_h2_phase)"},
    {"src_h2_phase",    "0.7853981633974483", 2, "harm2: фаза второй гармоники, рад"},
    {"src_cycles",      "0",        2, "PULSE: число циклов накачки (0 = выкл.); огибающая заменяет ramp_periods"},
    {"src_on_periods",  "0",        2, "PULSE: накачка в цикле, периодов"},
    {"src_off_periods", "0",        2, "PULSE: пауза (свободное затухание) в цикле, периодов"},
    {"src_pulse_edge",  "1",        2, "PULSE: длительность гладкого фронта огибающей, периодов"},
    {"bias_orientation","x",        0, "none | x | y | z | parallel"},
    {"H0_bias",         "4.0",      0, "поле подмагничивания"},
    {"sigma_m_leak",    "3.0",      0, "магнитная утечка JA/Hybrid"},
    {"sigma_e_left",    "3.0",      0, "проводимость левой стенки"},
    {"sigma_e_ferrite", "0.0",      0, "электропроводность феррита"},
    {"Ms",              "1.0",      0, "намагниченность насыщения (JA/Preisach)"},
    {"a_JA",            "0.3",      0, "JA: a"},
    {"alpha_JA",        "0.001",    0, "JA: alpha"},
    {"k_JA",            "0.15",     0, "JA: k"},
    {"c_JA",            "0.15",     0, "JA: c"},
    {"n_sub",           "2",        0, "JA: подшаги RK4"},
    {"n_fp",            "2",        0, "JA: итерации неподвижной точки"},
    {"n_newton",        "4",        0, "итерации Ньютона неявного шага"},
    {"Ms_llg",          "0.3",      0, "LLG: Ms"},
    {"gamma_llg",       "1.0",      0, "LLG: gamma"},
    {"alpha_llg",       "0.1",      0, "LLG: alpha"},
    {"skin_depth",      "0.06",     0, "глубина источника в стенке"},
    {"n_hyst_pr",       "14",       0, "Preisach: число гистеронов; Preisach2D: n_grid (если n_grid=0)"},
    {"n_grid",          "0",        0, "Preisach2D: узлов сетки на ось (>0 переопределяет n_hyst_pr)"},
    {"Hc_mean_pr",      "1.0",      0, "Preisach: средняя коэрцитивность"},
    {"Hc_sigma_pr",     "0.3",      0, "Preisach: разброс Hc"},
    {"Hb_sigma_pr",     "0.5",      0, "Preisach: разброс поля взаимодействия"},
    {"sigma_m_leak_pr", "3.0",      0, "Preisach: магнитная утечка (ноутбук НЕ передаёт sigma_m_leak сюда!)"},
    {"pr2d_algo",       "rows",     0, "Preisach2D: rows (быстро, O(n_grid)) | bits (как оригинал, O(n_grid^2))"},
    // --- скан резонанса (если omega0 <= 0)
    {"omega0",          "0",        0, ">0: частота задана, скан пропускается"},
    {"scan_lo",         "0.005",    0, "грубый скан: np.arange(scan_lo, scan_hi, scan_step)"},
    {"scan_hi",         "2.005",    0, ""},
    {"scan_step",       "0.005",    0, ""},
    {"fine_halfwidth",  "0.9",      0, "уточняющий скан: +-полуширина вокруг пика"},
    {"fine_step",       "0.001",    0, "шаг уточняющего скана"},
    {"scan_periods",    "3",        0, "периодов на точку скана"},
    {"scan_record_from","1",        0, "запись отклика с периода"},
    {"scan_amp",        "0.3",      0, "амплитуда в скане"},
    {"scan_ramp",       "1.0",      0, "разгон в скане, периодов"},
    // --- длинный прогон
    {"n_periods_total", "80",       0, "всего периодов"},
    {"record_from_period","15",     0, "запись с периода"},
    {"amp",             "1.0",      0, "амплитуда источника"},
    {"ramp_periods",    "2.0",      0, "плавный разгон, периодов"},
    {"probe_idx",       "0",        0, "индекс ячейки-пробы внутри феррита"},
    {"last_frac",       "0.5",      0, "доля записанных периодов для средних (как last_frac_force)"},
    {"length_unit_cm",  "1.0",      0, "калибровка force_per_kW (как в mendrive_ctypes.py)"},
    {"area_cm2",        "1.0",      0, ""},
    {"time_unit_s",     "1.0",      0, ""},
    // --- вывод
    {"out_dir",         "out",      1, "папка результатов"},
    {"ts_every",        "10",       0, "временной ряд: писать каждый k-й шаг (0 = не писать)"},
    {"ts_last_periods", "20",       0, "временной ряд: только последние K периодов (0 = вся запись)"},
    {"ts_format",       "csv",      0, "csv | bin (float64, столбцы в ts_columns.txt)"},
    {"fft_harmonics",   "8",        0, "ДПФ dTxx на гармониках k*omega0, k=0..K"},
    {"fft_bins",        "400",      0, "ДПФ на равномерной сетке [0, fft_wmax_factor*omega0]"},
    {"fft_wmax_factor", "4",        0, ""},
    // --- FIELDS: экспорт профилей полей для сверки с линейными моделями (README §9)
    {"fields_snap_phases", "0,0.25,0.5,0.75", 3, /* MODE: по умолчанию включено */ "снимки профилей в фазах периода, напр. 0,0.25,0.5,0.75 (пусто = нет)"},
    {"fields_snap_every_periods","0", 3, "снимки каждые K периодов начиная с fields_snap_from_period (0 = только последний период)"},
    {"fields_snap_from_period","-1", 3, "с какого периода снимки (-1 = record_from_period)"},
    {"fields_harm",     "1",        3, /* MODE: по умолчанию включено */ "номера гармоник для комплексных профилей, напр. 1 или 0,1,2,3 (пусто = нет)"},
    {"fields_harm_periods","0",     3, "накопление по последним K периодам (0 = то же окно, что для средних: last_frac)"},
    {"time_convention", "minus",    3, "minus: F=Re[F~ exp(-i w t)] (как в ноутбуках MenDrive_qnm*) | plus: exp(+i w t)"},
    {"fields_harm_normalize","none",3, "none | source: разделить на комплексную амплитуду источника j0 (= i*amp при minus)"},
    {"fields_every_x",  "1",        3, "прореживание узлов по x в CSV полей"},
    // --- служебные
    // --- GAP: диагностика тождества импульса в вакуумном зазоре (README §12); на динамику не влияет
    {"gap_diag",        "1",        1, "1 = D_T, D_g, R_gap в periods.csv и summary.txt; 0 = файлы в точности как раньше"},
    {"tensor_correction","none",    1, "none | user -- поправка Delta T_xx, Delta g_x (хуки extra_stress_xx / extra_momentum_x)"},
    // --- RAMP/SYNC (README §13.1--13.2): по умолчанию -- прежнее поведение бит-в-бит
    {"ramp_shape",      "linear",   2, "linear: разгон t/(ramp_periods*T) (как раньше) | cos2: (1-cos(pi t/(ramp_periods*T)))/2 -- гладкое включение"},
    {"period_sync",     "0",        2, "1 = dt = T/ceil(T/(dt_frac*dx)): целое число шагов на период -> нет стробоскопического алиасинга 2*omega0 (README §13.1)"},
    // --- FIX-HC: решатель неявного шага Preisach (README §14); по умолчанию -- прежний бит-в-бит
    {"preisach_solver", "cpp",      2, "Preisach и Preisach2D (rows/bits, FIX-HC2): cpp = прежний (демпф. секущая, n_newton итераций; невязка -> P_num) | exact = точный корень, частичное переключение реле на пороге (P_num = 0)"},
    // --- USERFORCE: сила по объёмной формуле пользователя (32.1*), вариант Б (README §13.4); на динамику не влияет
    {"user_force",      "0",        2, "1 = F_user_* (32.1*, вариант Б) и баланс Минковского по областям (F_M_*, R_M) в periods.csv и summary.txt"},
    {"user_force_jm_sign","1",      2, "знак члена -(1/c) j_m x D: 1 = «−» (дуальная сила Лоренца, по умолчанию) | -1 = «+» (как в (18.2))"},
    {"user_force_include_jump","0", 2, "1 = прибавить F_jump_vac (скачок тензора на гранях x=-a, x=+a, (32.6*)) к F_user -- ДВОЙНОЙ учёт грани (README §13.4)"},
    {"user_force_jump_tensor","EH", 2, "тензор для F_jump_vac: EH (вакуумный T(E,H); в 1D k=0 скачок = 0) | M (Минковский = дельта-сила граней) | EB (вакуумный T(E,B))"},
    // --- FIT: медленная мода и постоянная составляющая по periods.csv после прогона (README §13.3)
    {"gap_fit_slow",    "0",        1, "1 = МНК-фит G(t)=a+b*t+sum_j(A_j cos w_j t+B_j sin w_j t) и интегралов F_*: D_const=-b, F_*_const, ошибки -> summary.txt"},
    {"gap_fit_nharm",   "1",        1, "число медленных частот w_j (поиск по сетке RSS + золотое сечение)"},
    {"gap_fit_boot",    "200",      1, "реплик блочного бутстрэпа остатков для ошибки (0 = только МНК и AR(1))"},
    {"threads",         "1",        1, "потоков (ячейки феррита в прогоне; частоты в скане)"},
    {"checkpoint_every_periods","100", 1, "чекпойнт каждые K периодов"},
    {"checkpoint_every_sec","1800", 1, "...и не реже, чем раз в S секунд"},
    {"progress_every_periods","0",  1, "печать прогресса каждые K периодов (0 = авто, ~1%)"},
    {"force_resume",    "0",        1, "1 = продолжить, даже если конфиг отличается от чекпойнта"},
};

static std::string trim(const std::string& s) {
    size_t b = s.find_first_not_of(" \t\r\n"), e = s.find_last_not_of(" \t\r\n");
    return (b == std::string::npos) ? std::string() : s.substr(b, e - b + 1);
}

struct Config {
    std::map<std::string, std::string> kv;
    Config() { for (const auto& p : PARAMS) kv[p.key] = p.def; }
    static const ParamDef* def_of(const std::string& k) {
        for (const auto& p : PARAMS) if (k == p.key) return &p;
        return nullptr;
    }
    void set(const std::string& k, const std::string& v) {
        if (!def_of(k)) throw std::runtime_error("неизвестный параметр '" + k + "' (см. --help)");
        kv[k] = v;
    }
    const std::string& s(const std::string& k) const {
        auto it = kv.find(k);
        if (it == kv.end()) throw std::runtime_error("нет параметра " + k);
        return it->second;
    }
    double d(const std::string& k) const {
        const std::string& v = s(k);
        char* end = nullptr; errno = 0;
        double x = std::strtod(v.c_str(), &end);
        if (end == v.c_str() || *end != '\0' || errno == ERANGE)
            throw std::runtime_error("параметр " + k + ": не число '" + v + "'");
        return x;
    }
    long long i(const std::string& k) const {
        double x = d(k);
        if (x != std::floor(x) || std::fabs(x) > 9e15)
            throw std::runtime_error("параметр " + k + ": ожидалось целое, получено '" + s(k) + "'");
        return (long long)x;
    }
    void load_file(const std::string& path) {
        std::ifstream in(path);
        if (!in) throw std::runtime_error("не удалось открыть конфиг " + path);
        std::string line; int ln = 0;
        while (std::getline(in, line)) {
            ++ln;
            size_t h = line.find('#'); if (h != std::string::npos) line = line.substr(0, h);
            line = trim(line);
            if (line.empty()) continue;
            size_t eq = line.find('=');
            if (eq == std::string::npos)
                throw std::runtime_error(path + ":" + std::to_string(ln) + ": ожидалось ключ=значение");
            set(trim(line.substr(0, eq)), trim(line.substr(eq + 1)));
        }
    }
    std::string signature() const {
        std::ostringstream o;
        // MODE: kind 2 -- только если отличается от умолчания (совместимость старых чекпойнтов)
        for (const auto& p : PARAMS)
            if (p.kind == 0 || (p.kind == 2 && s(p.key) != p.def)) o << p.key << '=' << s(p.key) << '\n';
        return o.str();
    }
    // FIELDS: подпись параметров экспорта (kind 3) -- хранится в checkpoint_fields.bin
    std::string fields_signature() const {
        std::ostringstream o;
        for (const auto& p : PARAMS) if (p.kind == 3) o << p.key << '=' << s(p.key) << '\n';
        return o.str();
    }
    void dump(FILE* f) const { for (const auto& p : PARAMS) fprintf(f, "%s=%s\n", p.key, s(p.key).c_str()); }
};

static int code_of(const std::string& v, const std::vector<std::pair<std::string, int>>& m, const char* what) {
    for (const auto& p : m) if (p.first == v) return p.second;
    std::string opts;
    for (const auto& p : m) { if (!opts.empty()) opts += ", "; opts += p.first; }
    throw std::runtime_error(std::string(what) + ": неизвестное значение '" + v + "' (допустимо: " + opts + ")");
}
static int ferrite_code(const Config& c) {
    return code_of(c.s("ferrite_model"), {{"JA", JA}, {"LLG", LLG}, {"Hybrid", Hybrid},
                   {"Preisach", Preisach}, {"Preisach2D", Preisach2D}, {"Linear", Linear}}, "ferrite_model");
}
static int excitation_code(const Config& c) {
    // MODE: прежние имена + новые (таблица соответствия driving_mode -- README §8)
    return code_of(c.s("excitation_mode"), {{"magnetic_right", EXC_JM_Z_RIGHT}, {"electric_left", EXC_JE_Y_LEFT},
                   {"jm_z_right", EXC_JM_Z_RIGHT}, {"je_y_left", EXC_JE_Y_LEFT}, {"je_z_left", EXC_JE_Z_LEFT},
                   {"jm_y_right", EXC_JM_Y_RIGHT}, {"je_y_right", EXC_JE_Y_RIGHT}, {"je_z_right", EXC_JE_Z_RIGHT},
                   {"jm_z_left", EXC_JM_Z_LEFT}, {"jm_y_left", EXC_JM_Y_LEFT}}, "excitation_mode");
}
static int polarization_code(const Config& c) {
    return code_of(c.s("polarization"), {{"auto", POL_AUTO}, {"TE", POL_TE}, {"TM", POL_TM}, {"both", POL_BOTH}}, "polarization");
}
static int bias_code(const Config& c) {
    return code_of(c.s("bias_orientation"), {{"none", 0}, {"x", 1}, {"y", 2}, {"z", 3}, {"parallel", 4}}, "bias_orientation");
}
static int pr2d_algo_code(const Config& c) {
    return code_of(c.s("pr2d_algo"), {{"bits", PR2D_BITS}, {"rows", PR2D_ROWS}}, "pr2d_algo");
}
// WAVE/GAP
static int waveform_code(const Config& c) {
    return code_of(c.s("src_waveform"), {{"sine", WF_SINE}, {"saw", WF_SAW}, {"saw_rev", WF_SAW_REV},
                   {"square_asym", WF_SQUARE_ASYM}, {"harm2", WF_HARM2}}, "src_waveform");
}
static int norm_code(const Config& c) {
    return code_of(c.s("src_norm"), {{"rms", NORM_RMS}, {"peak", NORM_PEAK}}, "src_norm");
}
static int tensor_code(const Config& c) {
    return code_of(c.s("tensor_correction"), {{"none", TC_NONE}, {"user", TC_USER}}, "tensor_correction");
}
static int effective_n_hyst(const Config& c) {
    long long n = c.i("n_hyst_pr");
    if (ferrite_code(c) == Preisach2D && c.i("n_grid") > 0) n = c.i("n_grid");
    if (n < 1 || n > 1000000) throw std::runtime_error("n_hyst_pr/n_grid вне диапазона [1, 1e6]");
    return (int)n;
}

// RAMP/USERFORCE
static int ramp_code(const Config& c) {
    return code_of(c.s("ramp_shape"), {{"linear", 0}, {"cos2", 1}}, "ramp_shape");
}
static int jump_tensor_code(const Config& c) {
    return code_of(c.s("user_force_jump_tensor"), {{"EH", UFJ_EH}, {"M", UFJ_M}, {"EB", UFJ_EB}}, "user_force_jump_tensor");
}
// SYNC: dt = T/spp, spp = ceil(T/(dt_frac*dx)) -> ровно spp шагов на период; dt <= dt_frac*dx (Курант не хуже).
// Считается в double теми же выражениями, что T = 2 pi/omega в plan_run и fdtd1d_ref.py (sync_dt), чтобы числа
// шагов int(n_periods*T/dt) совпадали с numpy-эталоном.
static double synced_dt(const Config& c, double omega) {
    const double a = c.d("a"), h_l = c.d("h_l"), h_r = c.d("h_r");
    const double dx = ((a + h_r) - (-(a + h_l))) / (double)c.i("N");
    const double T = 2 * M_PI / omega;
    const double spp = std::max(1.0, std::ceil(T / (c.d("dt_frac") * dx) - 1e-9));
    return T / spp;
}

// SYNC: omega_sync > 0 и period_sync=1 -> dt = synced_dt (иначе dt = dt_frac*dx, как раньше)
static std::unique_ptr<MenDriveSim> make_sim(const Config& c, int threads, double omega_sync = 0.0) {
    ModeOptions mo;   // MODE
    mo.polarization = polarization_code(c);
    mo.src_k_phase = c.d("src_k_phase");
    mo.src_sigma_fix = (int)c.i("src_sigma_fix");
    mo.eps_left = c.d("eps_left"); mo.eps_ferrite = c.d("eps_ferrite");
    mo.mu_yy_lin = c.d("mu_yy_lin"); mo.mu_zz_lin = c.d("mu_zz_lin");
    // WAVE/PULSE
    mo.src_waveform = waveform_code(c); mo.src_norm = norm_code(c);
    mo.src_edge = c.d("src_edge"); mo.src_duty = c.d("src_duty");
    mo.src_time_reverse = (int)c.i("src_time_reverse");
    mo.src_h2 = c.d("src_h2"); mo.src_h2_phase = c.d("src_h2_phase");
    mo.src_cycles = (int)c.i("src_cycles");
    mo.src_on_periods = c.d("src_on_periods"); mo.src_off_periods = c.d("src_off_periods");
    mo.src_pulse_edge = c.d("src_pulse_edge");
    // RAMP/SYNC
    mo.ramp_shape = ramp_code(c);
    mo.preisach_solver = code_of(c.s("preisach_solver"), {{"cpp", 0}, {"exact", 1}}, "preisach_solver");   // FIX-HC
    if (c.i("period_sync") != 0 && omega_sync > 0) mo.dt_override = synced_dt(c, omega_sync);
    return std::unique_ptr<MenDriveSim>(new MenDriveSim(
        (int)c.i("N"), c.d("a"), c.d("h_l"), c.d("h_r"), c.d("dt_frac"),
        excitation_code(c), ferrite_code(c), bias_code(c), c.d("H0_bias"),
        c.d("sigma_m_leak"), c.d("sigma_e_left"), c.d("sigma_e_ferrite"),
        c.d("Ms"), c.d("a_JA"), c.d("alpha_JA"), c.d("k_JA"), c.d("c_JA"),
        (int)c.i("n_sub"), (int)c.i("n_fp"), (int)c.i("n_newton"),
        c.d("Ms_llg"), c.d("gamma_llg"), c.d("alpha_llg"), c.d("skin_depth"),
        effective_n_hyst(c), c.d("Hc_mean_pr"), c.d("Hc_sigma_pr"), c.d("Hb_sigma_pr"),
        c.d("sigma_m_leak_pr"), pr2d_algo_code(c), threads, mo));
}

// MODE: тангенциальное H «своей» пары в ячейке-пробе: Hz для TE (и both -- как раньше), Hy для TM.
static inline double probe_H(const MenDriveSim& sim, int gi) {
    if (gi < 0) return 0.0;
    return (sim.upd_TE) ? (double)sim.Hz[gi] : (double)sim.Hy[gi];
}

// ============================================================================
// Утилиты
// ============================================================================
struct Kahan {   // компенсированная сумма (точность ~ np.mean с попарным суммированием)
    double s = 0.0, c = 0.0;
    void add(double x) { double y = x - c; double t = s + y; c = (t - s) - y; s = t; }
};

static double peak_rss_mb() {
    struct rusage ru; getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
    return ru.ru_maxrss / (1024.0 * 1024.0);   // macOS: байты
#else
    return ru.ru_maxrss / 1024.0;              // Linux: килобайты
#endif
}

static std::string fmt_dur(double sec) {
    if (!(sec >= 0) || !std::isfinite(sec)) return "?";
    long long s = (long long)(sec + 0.5);
    char buf[64];
    if (s >= 3600) snprintf(buf, sizeof buf, "%lldч %02lldм %02lldс", s / 3600, (s / 60) % 60, s % 60);
    else if (s >= 60) snprintf(buf, sizeof buf, "%lldм %02lldс", s / 60, s % 60);
    else snprintf(buf, sizeof buf, "%lldс", s);
    return buf;
}

static std::string fmt_bytes(double b) {
    char buf[64];
    if (b >= 1024.0 * 1024 * 1024) snprintf(buf, sizeof buf, "%.2f ГБ", b / (1024.0 * 1024 * 1024));
    else if (b >= 1024.0 * 1024) snprintf(buf, sizeof buf, "%.1f МБ", b / (1024.0 * 1024));
    else if (b >= 1024.0) snprintf(buf, sizeof buf, "%.1f КБ", b / 1024.0);
    else snprintf(buf, sizeof buf, "%.0f Б", b);
    return buf;
}

// np.arange(lo, hi, step): длина ceil((hi-lo)/step), элементы lo + k*step
static std::vector<double> arange(double lo, double hi, double step) {
    std::vector<double> v;
    if (!(step > 0)) return v;
    double n = std::ceil((hi - lo) / step);
    if (!(n > 0)) return v;
    for (long long k = 0; k < (long long)n; ++k) v.push_back(lo + k * step);
    return v;
}

static long long nanargmax(const std::vector<double>& v) {   // первый максимум, NaN пропускаются
    long long best = -1;
    for (size_t i = 0; i < v.size(); ++i)
        if (!std::isnan(v[i]) && (best < 0 || v[i] > v[(size_t)best])) best = (long long)i;
    return best;
}

// int(n_periods*T/dt) как в mendrive_ctypes.py
static int64_t n_steps_for(double n_periods, double T, double dt) { return (int64_t)(n_periods * T / dt); }
// FIX-HC: при period_sync=1 (dt = T/spp) произведение n_periods*T/dt в double бывает n*spp - 1e-12 -> усечение теряло
// шаг (N=80, dt_frac=0.1: 734 из 3000 целых n, в т.ч. record_from_period=15): последний период не закрывался, блоки
// сдвигались на шаг. С допуском 1e-9 число шагов = n*spp точно; без period_sync -- прежняя формула (бит-в-бит).
static int64_t n_steps_sync(const Config& c, double n_periods, double T, double dt) {
    if (c.i("period_sync") != 0) return (int64_t)std::floor(n_periods * T / dt + 1e-9);
    return n_steps_for(n_periods, T, dt);
}

struct ProbeVals { double Hn, Mx, My, Mz, HzJA, MzJA; };
// Значения пробы -- в точности как пишет mendrive_run().
static ProbeVals probe_values(const MenDriveSim& sim, int probe_idx, int gi) {
    ProbeVals v{0, 0, 0, 0, 0, 0};
    v.Hn = probe_H(sim, gi);   // MODE: для TM-режимов -- Hy (для TE/both -- Hz, как раньше)
    if (sim.n_fer <= 0) return v;
    if (sim.ferrite_model == Linear) return v;   // MODE: у Linear нет состояния M
    if (sim.ferrite_model == JA) v.My = (double)sim.M_field[probe_idx];
    else if (sim.ferrite_model == LLG) {
        const Vec3& M = sim.M_llg[probe_idx]; v.Mx = (double)M.x; v.My = (double)M.y; v.Mz = (double)M.z;
    } else if (sim.ferrite_model == Hybrid) {
        const Vec3& M = sim.hyb_M[probe_idx]; v.Mx = (double)M.x; v.My = (double)M.y; v.Mz = (double)M.z;
        v.HzJA = (double)sim.last_HzJA[probe_idx]; v.MzJA = (double)sim.hyb_M_field[probe_idx];
    } else v.My = (double)sim.pr_M[probe_idx];
    return v;
}

// ============================================================================
// Скан резонанса (порт scan_resonance_cpp)
// ============================================================================
// Отклик = (max Hn - min Hn)/2 по записанной части; NaN при «взрыве» или пустой записи.
// Как и в ноутбуке, проба в скане -- ячейка 0 феррита (probe_idx не передаётся).
static double scan_response(const Config& c, double w, bool& stopped) {
    auto sim = make_sim(c, 1);
    const double dt = (double)sim->dt, T = 2 * M_PI / w;
    const int64_t nsteps = n_steps_for((double)c.d("scan_periods"), T, dt);
    const int64_t rs = n_steps_for((double)c.d("scan_record_from"), T, dt);
    if (nsteps - rs <= 0) return NaN;
    const int gi = sim->probe_global_index(0);
    const double amp = c.d("scan_amp"), ramp = c.d("scan_ramp");
    double mx = -std::numeric_limits<double>::infinity(), mn = std::numeric_limits<double>::infinity();
    int64_t nrec = 0; bool blew = false;
    for (int64_t n = 0; n < nsteps; ++n) {
        sim->step_once(w, amp, ramp, T);
        if (n >= rs) {
            double h = probe_H(*sim, gi);   // MODE: Hz (TE/both) или Hy (TM)
            mx = std::max(mx, h); mn = std::min(mn, h); ++nrec;
        }
        if (!sim->fields_finite()) { blew = true; break; }
        if ((n & 1023) == 0 && g_stop) { stopped = true; return NaN; }
    }
    if (blew || nrec == 0) return NaN;
    return (mx - mn) / 2;
}

// Скан набора частот; результаты построчно дописываются в scan_<name>.csv
// (сразу после каждой частоты), поэтому прерванный скан продолжается с места.
static bool run_scan(const Config& c, const std::string& name, const std::vector<double>& freqs,
                     int threads, const fs::path& out_dir, bool reuse, std::vector<double>& resp) {
    resp.assign(freqs.size(), NaN);
    std::vector<char> done(freqs.size(), 0);
    const fs::path path = out_dir / ("scan_" + name + ".csv");
    size_t n_reused = 0;
    const bool exists = fs::exists(path);
    if (reuse && exists) {
        std::ifstream in(path.string());
        std::string line;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == 'i') continue;
            std::istringstream ss(line);
            std::string a, b, r;
            if (!std::getline(ss, a, ',') || !std::getline(ss, b, ',') || !std::getline(ss, r, ',')) continue;
            size_t idx = (size_t)std::strtoull(a.c_str(), nullptr, 10);
            double w = std::strtod(b.c_str(), nullptr), v = std::strtod(r.c_str(), nullptr);
            if (idx < freqs.size() && std::fabs(w - freqs[idx]) <= 1e-9 * std::max(1.0, std::fabs(freqs[idx])) && !done[idx]) {
                resp[idx] = v; done[idx] = 1; ++n_reused;
            }
        }
    }
    FILE* f = fopen(path.string().c_str(), (reuse && exists) ? "ab" : "wb");
    if (!f) throw std::runtime_error("не удалось открыть " + path.string());
    if (!(reuse && exists)) { fprintf(f, "idx,omega,resp\n"); fflush(f); }

    std::vector<size_t> pending;
    for (size_t i = 0; i < freqs.size(); ++i) if (!done[i]) pending.push_back(i);
    // оценка объёма работы: сумма шагов по всем частотам
    double dt = 0.0;
    { auto probe = make_sim(c, 1); dt = (double)probe->dt; }
    double total_steps = 0;
    for (size_t i : pending) total_steps += (double)n_steps_for(c.d("scan_periods"), 2 * M_PI / freqs[i], dt);
    printf("[scan %s] частот: %zu (уже посчитано: %zu), шагов FDTD к выполнению: %.3g, потоков: %d\n",
           name.c_str(), freqs.size(), n_reused, total_steps, threads);

    std::atomic<size_t> next{0};
    std::mutex mtx;
    size_t n_now = 0;
    const auto t0 = std::chrono::steady_clock::now();
    const size_t print_every = std::max<size_t>(1, pending.size() / 40);
    auto worker = [&]() {
        for (;;) {
            if (g_stop) return;
            size_t q = next.fetch_add(1);
            if (q >= pending.size()) return;
            size_t idx = pending[q];
            bool st = false;
            double r = scan_response(c, freqs[idx], st);
            if (st) return;
            std::lock_guard<std::mutex> lk(mtx);
            resp[idx] = r; done[idx] = 1;
            fprintf(f, "%zu,%.17g,%.17g\n", idx, freqs[idx], r); fflush(f);
            ++n_now;
            if (n_now % print_every == 0 || n_now == pending.size()) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                printf("[scan %s] %zu/%zu  omega=%.6g  отклик=%.6g  прошло %s\n", name.c_str(), n_now,
                       pending.size(), freqs[idx], r, fmt_dur(el).c_str());
            }
        }
    };
    std::vector<std::thread> th;
    for (int t = 1; t < threads; ++t) th.emplace_back(worker);
    worker();
    for (auto& x : th) x.join();
    fclose(f);
    return !g_stop;
}

// ============================================================================
// Длинный прогон: потоковая статистика
// ============================================================================
struct RunState {
    // план (однозначно задаётся конфигом и omega)
    double omega = 0, T = 0, dt = 0;
    int64_t nsteps = 0, record_start = 0, n_rec = 0, spp = 1, n_use = 0, win_start = 0, ts_from = 0;
    // прогресс
    int64_t n_done = 0; int32_t blew_up = 0; int64_t rec_count = 0; double wall_prev = 0;
    // окно усреднения (последние n_use записанных шагов, как в force_per_power/check_energy_balance)
    Kahan w_dTxx, w_P, w_Psrc, w_Pdiss, w_Pe, w_Pm, w_Pmag, w_Pnum; int64_t w_count = 0;
    double w_Hmin = std::numeric_limits<double>::infinity(), w_Hmax = -std::numeric_limits<double>::infinity();
    // текущий блок из spp записанных шагов (период) -- для таблицы сходимости
    Kahan b_dTxx, b_P, b_Psrc, b_Pdiss, b_Pnum; int64_t b_count = 0, blocks_done = 0;
    double b_Hmin = std::numeric_limits<double>::infinity(), b_Hmax = -std::numeric_limits<double>::infinity();
    Kahan cum_F, cum_P, cum_Psrc;
    // кольцевой буфер последнего периода (петля гистерезиса)
    std::vector<double> ring_H, ring_M; int64_t ring_pos = 0, ring_filled = 0;
    // ДПФ dTxx с окном Ханна по всей записи, на выбранных частотах
    std::vector<double> fft_w, fft_re, fft_im, fft_zr, fft_zi;
    // размеры выходных файлов на момент чекпойнта
    uint64_t per_bytes = 0, ts_bytes = 0;
};

static void plan_run(const Config& c, double omega, double dt, RunState& R) {
    R.omega = omega; R.dt = dt; R.T = 2 * M_PI / omega;
    R.nsteps = n_steps_sync(c, c.d("n_periods_total"), R.T, dt);            // FIX-HC
    R.record_start = n_steps_sync(c, c.d("record_from_period"), R.T, dt);   // FIX-HC
    R.n_rec = std::max<int64_t>(0, R.nsteps - R.record_start);
    R.spp = std::max<int64_t>(1, (int64_t)std::nearbyint(R.T / dt));      // = round(T/dt)
    const int64_t n_periods = std::max<int64_t>(1, R.n_rec / R.spp);
    R.n_use = std::max<int64_t>(1, (int64_t)((double)n_periods * c.d("last_frac"))) * R.spp;
    R.n_use = std::min(R.n_use, R.n_rec);
    R.win_start = R.nsteps - R.n_use;
    const long long tl = c.i("ts_last_periods");
    R.ts_from = (tl > 0) ? std::max<int64_t>(R.record_start, R.nsteps - (int64_t)tl * R.spp) : R.record_start;
    R.ring_H.assign((size_t)R.spp, 0.0); R.ring_M.assign((size_t)R.spp, 0.0);
    R.fft_w.clear();
    const long long K = c.i("fft_harmonics");
    for (long long k = 0; k <= K; ++k) R.fft_w.push_back((double)k * omega);
    const long long B = c.i("fft_bins");
    const double wmax = c.d("fft_wmax_factor") * omega;
    if (B >= 2) for (long long m = 0; m < B; ++m) R.fft_w.push_back(wmax * (double)m / (double)(B - 1));
    R.fft_re.assign(R.fft_w.size(), 0.0); R.fft_im.assign(R.fft_w.size(), 0.0);
    R.fft_zr.assign(R.fft_w.size(), 1.0); R.fft_zi.assign(R.fft_w.size(), 0.0);
}

template <class F> static bool io_run(RunState& R, F&& P) {
    bool ok = true;
    ok = ok && P(R.omega) && P(R.T) && P(R.dt) && P(R.nsteps) && P(R.record_start) && P(R.n_rec)
            && P(R.spp) && P(R.n_use) && P(R.win_start) && P(R.ts_from);
    ok = ok && P(R.n_done) && P(R.blew_up) && P(R.rec_count) && P(R.wall_prev);
    ok = ok && P(R.w_dTxx) && P(R.w_P) && P(R.w_Psrc) && P(R.w_Pdiss) && P(R.w_Pe) && P(R.w_Pm)
            && P(R.w_Pmag) && P(R.w_Pnum) && P(R.w_count) && P(R.w_Hmin) && P(R.w_Hmax);
    ok = ok && P(R.b_dTxx) && P(R.b_P) && P(R.b_Psrc) && P(R.b_Pdiss) && P(R.b_Pnum) && P(R.b_count)
            && P(R.blocks_done) && P(R.b_Hmin) && P(R.b_Hmax) && P(R.cum_F) && P(R.cum_P) && P(R.cum_Psrc);
    ok = ok && P(R.ring_pos) && P(R.ring_filled) && P(R.per_bytes) && P(R.ts_bytes);
    return ok;
}
static bool save_run(FILE* f, RunState& R) {
    bool ok = io_run(R, [&](auto& x) { return ck_write_pod(f, x); });
    return ok && ck_write_vec(f, R.ring_H) && ck_write_vec(f, R.ring_M) && ck_write_vec(f, R.fft_w)
              && ck_write_vec(f, R.fft_re) && ck_write_vec(f, R.fft_im) && ck_write_vec(f, R.fft_zr)
              && ck_write_vec(f, R.fft_zi);
}
static bool load_run(FILE* f, RunState& R) {
    bool ok = io_run(R, [&](auto& x) { return ck_read_pod(f, x); });
    return ok && ck_read_vec(f, R.ring_H) && ck_read_vec(f, R.ring_M) && ck_read_vec(f, R.fft_w)
              && ck_read_vec(f, R.fft_re) && ck_read_vec(f, R.fft_im) && ck_read_vec(f, R.fft_zr)
              && ck_read_vec(f, R.fft_zi);
}

// ============================================================================
// GAP/PULSE: накопители диагностики зазора (long double, Кэхэн). Пишутся в чекпойнт ОТДЕЛЬНЫМ
// блоком 'GAPD' в конце файла: старые чекпойнты (без блока) читаются, диагностика текущего
// незавершённого периода/окна/цикла тогда помечается недействительной (NaN).
// ============================================================================
struct KahanL {
    long double s = 0.0L, c = 0.0L;
    void add(long double x) { long double y = x - c; long double t = s + y; c = (t - s) - y; s = t; }
};
struct GapState {
    int32_t blk_valid = 0, win_valid = 0, cyc_valid = 0, pad_ = 0;
    long double G_blk0 = 0, Gx_blk0 = 0, G_win0 = 0, Gx_win0 = 0, G_cyc0 = 0, Gx_cyc0 = 0;
    KahanL b_DT, b_DTc, b_sc;                 // период: sum T^Y(iR)-T^Y(iL), то же с поправкой, |T^Y(iR)|+|T^Y(iL)|
    KahanL w_DT, w_DTc, w_sc;                 // окно усреднения (last_frac)
    long double Rrel_max = 0;                 // max |R|/scale по периодам
    // PULSE: текущий цикл (интегралы по времени)
    KahanL c_imp, c_imp_old, c_impc, c_sc, c_Esrc, c_Ediss, c_Enum;
    int64_t cycles_done = 0, src_n = 0;
    KahanL cum_imp, cum_imp_old, cum_dG;      // все завершённые циклы
    KahanL src_imp, src_imp_old, src_dG, src_R, src_impc, src_Esrc, src_Ediss;   // циклы с накачкой
    long double Rimp_rel_max = 0;
    uint64_t pul_bytes = 0;
};
static const char GAP_MAGIC[4] = {'G', 'A', 'P', 'D'};
static const long double C_LIGHT = 2.99792458e10L;   // см/с: Н/кВт = 1e5*F/(c*P_src) (README §12.5)
static const char* GAP_COLS = ",D_T,D_g,R_gap,R_rel,dTxx_minus_D_T,D_T_corr,D_g_corr,R_corr,G_gap";
static const char* PUL_COLS = "cycle,t_end,src_on,valid,impulse,impulse_old,dG,R_imp,R_rel,impulse_corr,dG_corr,R_corr,"
                              "E_src,E_diss,E_num,W_field_end,G_end,cum_impulse,cum_impulse_old,N_s_per_kJ";
static bool save_gap(FILE* f, const GapState& g) {
    const uint32_t sz = sizeof(GapState);
    return fwrite(GAP_MAGIC, 1, 4, f) == 4 && ck_write_pod(f, sz) && ck_write_pod(f, g);
}
static bool load_gap(FILE* f, GapState& g) {
    char mg[4]; uint32_t sz = 0;
    if (fread(mg, 1, 4, f) != 4 || std::memcmp(mg, GAP_MAGIC, 4) != 0) return false;
    if (!ck_read_pod(f, sz) || sz != sizeof(GapState)) return false;
    GapState tmp;
    if (!ck_read_pod(f, tmp)) return false;
    g = tmp;
    return true;
}

// ============================================================================
// USERFORCE: накопители силы пользователя и баланса Минковского (README §13.4). Пишутся в чекпойнт
// блоком 'UFRC' сразу после 'GAPD' (только при user_force=1). Из чекпойнта без блока текущие период/окно -> NaN.
// ============================================================================
enum { UF_UL, UF_UF, UF_UR, UF_US, UF_FACES, UF_DYN, UF_JUMP, UF_PECL, UF_ML, UF_MR, UF_MS, UF_DT, UF_SC, UF_NACC };
static const char* UF_NAMES[UF_SC] = {"F_user_left", "F_user_ferrite", "F_user_right", "F_user_sum", "F_user_faces",
                                      "F_user_dyn", "F_jump_vac", "F_pec_L", "F_M_left", "F_M_right", "F_M_sum", "D_T_flux"};
static const char* UF_COLS = ",F_user_left,F_user_ferrite,F_user_right,F_user_sum,F_user_faces,F_user_dyn,F_jump_vac,"
                             "F_pec_L,F_M_left,F_M_right,F_M_sum,D_T_flux,dGb_dt,R_M,R_M_rel,G_L,G_R";
struct UFState {
    int32_t blk_valid = 0, win_valid = 0, pad0_ = 0, pad1_ = 0;
    long double Gb_blk0 = 0, Gb_win0 = 0;     // G_L + G_R в начале периода / окна
    long double Rrel_max = 0;                 // max |R_M|/scale по периодам
    KahanL b[UF_NACC], w[UF_NACC];            // суммы по шагам: период, окно (last_frac)
};
static const char UF_MAGIC[4] = {'U', 'F', 'R', 'C'};
static bool save_uf(FILE* f, const UFState& u) {
    const uint32_t sz = sizeof(UFState);
    return fwrite(UF_MAGIC, 1, 4, f) == 4 && ck_write_pod(f, sz) && ck_write_pod(f, u);
}
static bool load_uf(FILE* f, UFState& u) {
    char mg[4]; uint32_t sz = 0;
    if (fread(mg, 1, 4, f) != 4 || std::memcmp(mg, UF_MAGIC, 4) != 0) return false;
    if (!ck_read_pod(f, sz) || sz != sizeof(UFState)) return false;
    UFState tmp;
    if (!ck_read_pod(f, tmp)) return false;
    u = tmp;
    return true;
}
// мгновенные (за шаг) значения столбцов из вкладов областей; s -- user_force_jm_sign, inc -- user_force_include_jump
static void uf_combine(const UFSide& L, const UFSide& R, long double s, int inc, long double* v) {
    v[UF_UL] = L.je + s * L.jm + L.fe + L.fm + L.dyn + L.pec + inc * L.jump;   // левая стенка + её PEC (x = x_min)
    v[UF_UF] = R.je + s * R.jm + R.fe + R.fm + R.dyn + inc * R.jump;           // феррит (объём + грань x = +a)
    v[UF_UR] = R.pec;                                                           // PEC за ферритом (x = x_max)
    v[UF_US] = v[UF_UL] + v[UF_UF] + v[UF_UR];
    v[UF_FACES] = L.fe + L.fm + R.fe + R.fm;
    v[UF_DYN] = L.dyn + R.dyn;
    v[UF_JUMP] = L.jump + R.jump;
    v[UF_PECL] = L.pec;
    v[UF_ML] = L.je + L.jm + L.fe + L.fm + L.pec;                               // Минковский (знак «−», без f_dyn)
    v[UF_MR] = R.je + R.jm + R.fe + R.fm + R.pec;
    v[UF_MS] = v[UF_ML] + v[UF_MR];
}

// ============================================================================
// FIT: медленная мода и постоянная составляющая по periods.csv (README §13.3)
//   y(t) = a + b t + sum_j (A_j cos w_j t + B_j sin w_j t),  МНК (модифицированный Грам--Шмидт, long double).
//   Для G_gap: D_const = -b. Для сил F_*: y = int F dt (кумулятивная сумма F_k*tau), F_const = b.
//   w_j: минимум RSS на логарифмической сетке [0.2 цикла за окно, 0.98 Найквиста периода] + золотое сечение.
//   Ошибка b: max(МНК*sqrt((1+rho)/(1-rho)) [AR(1)], блочный бутстрэп остатков (блок = 2 времени корреляции,
//   ω фиксированы), систематика окна |b(без 1-й четверти) - b|, |b(без последней четверти) - b|).
// ============================================================================
struct QRFit {
    int n = 0, p = 0;
    std::vector<std::vector<long double>> Q, Rm;
    bool factor(const std::vector<std::vector<long double>>& X) {
        p = (int)X.size(); n = p ? (int)X[0].size() : 0;
        if (p == 0 || n <= p) return false;
        Q = X; Rm.assign((size_t)p, std::vector<long double>((size_t)p, 0.0L));
        for (int j = 0; j < p; ++j) {
            long double n0 = 0; for (int k = 0; k < n; ++k) n0 += Q[j][k] * Q[j][k];
            n0 = std::sqrt(n0);
            for (int pass = 0; pass < 2; ++pass)          // повторная ортогонализация («twice is enough»)
                for (int i = 0; i < j; ++i) {
                    long double r = 0; for (int k = 0; k < n; ++k) r += Q[i][k] * Q[j][k];
                    Rm[i][j] += r; for (int k = 0; k < n; ++k) Q[j][k] -= r * Q[i][k];
                }
            long double nn = 0; for (int k = 0; k < n; ++k) nn += Q[j][k] * Q[j][k];
            nn = std::sqrt(nn);
            if (!(nn > 1e-12L * n0) || !(n0 > 0)) return false;   // столбцы (почти) линейно зависимы
            Rm[j][j] = nn; for (int k = 0; k < n; ++k) Q[j][k] /= nn;
        }
        return true;
    }
    void solve(const std::vector<long double>& y, std::vector<long double>& c, std::vector<long double>& r) const {
        r = y; std::vector<long double> qy((size_t)p, 0.0L);
        for (int j = 0; j < p; ++j) {
            long double s = 0; for (int k = 0; k < n; ++k) s += Q[j][k] * r[k];
            qy[j] = s; for (int k = 0; k < n; ++k) r[k] -= s * Q[j][k];
        }
        c.assign((size_t)p, 0.0L);
        for (int i = p - 1; i >= 0; --i) {
            long double s = qy[i]; for (int j = i + 1; j < p; ++j) s -= Rm[i][j] * c[j];
            c[i] = s / Rm[i][i];
        }
    }
    long double inv_diag(int idx) const {   // [(X^T X)^{-1}]_{idx,idx} = sum_j (R^{-1})_{idx,j}^2
        std::vector<std::vector<long double>> Ri((size_t)p, std::vector<long double>((size_t)p, 0.0L));
        for (int j = 0; j < p; ++j)
            for (int i = j; i >= 0; --i) {
                long double s = (i == j) ? 1.0L : 0.0L;
                for (int k = i + 1; k <= j; ++k) s -= Rm[i][k] * Ri[k][j];
                Ri[i][j] = s / Rm[i][i];
            }
        long double d = 0; for (int j = idx; j < p; ++j) d += Ri[idx][j] * Ri[idx][j];
        return d;
    }
};
struct SlowFit {
    bool ok = false; int n = 0, p = 0, boot_L = 0, n_boot = 0;
    std::vector<double> w, amp;
    int acf_lag = 0;
    double b = NaN, se_ols = NaN, se_ar1 = NaN, se_boot = NaN, se_sys = NaN, rho = NaN, rms = NaN, maxres = NaN, t_span = NaN;
    double err() const {   // max(AR(1), бутстрэп, чувствительность к окну)
        double e = se_ar1;
        if (std::isfinite(se_boot) && !(se_boot <= e)) e = se_boot;
        if (std::isfinite(se_sys) && !(se_sys <= e)) e = se_sys;
        return e;
    }
};
static void slow_design(const std::vector<long double>& t, long double t0, long double hs, const std::vector<double>& w,
                        std::vector<std::vector<long double>>& X) {
    const size_t n = t.size();
    X.assign(2 + 2 * w.size(), std::vector<long double>(n, 0.0L));
    for (size_t k = 0; k < n; ++k) {
        const long double tc = t[k] - t0;
        X[0][k] = 1.0L; X[1][k] = tc / hs;
        for (size_t j = 0; j < w.size(); ++j) {
            X[2 + 2 * j][k] = std::cos((long double)w[j] * tc);
            X[3 + 2 * j][k] = std::sin((long double)w[j] * tc);
        }
    }
}
static long double slow_rss(const std::vector<long double>& t, const std::vector<long double>& y, long double t0,
                            long double hs, const std::vector<double>& w) {
    std::vector<std::vector<long double>> X; slow_design(t, t0, hs, w, X);
    QRFit qr; if (!qr.factor(X)) return std::numeric_limits<long double>::infinity();
    std::vector<long double> c, r; qr.solve(y, c, r);
    long double s = 0; for (long double v : r) s += v * v;
    return s;
}
// наклон b при фиксированных w по строкам [i0, i1) (для оценки чувствительности к окну)
static double slope_fixed(const std::vector<long double>& t, const std::vector<long double>& y, const std::vector<double>& w,
                          size_t i0, size_t i1) {
    if (i1 <= i0 + 2 * w.size() + 4) return NaN;
    std::vector<long double> ts(t.begin() + i0, t.begin() + i1), ys(y.begin() + i0, y.begin() + i1);
    const long double t0 = 0.5L * (ts.front() + ts.back()), hs = 0.5L * (ts.back() - ts.front());
    if (!(hs > 0)) return NaN;
    std::vector<std::vector<long double>> X; slow_design(ts, t0, hs, w, X);
    QRFit qr; if (!qr.factor(X)) return NaN;
    std::vector<long double> c, r; qr.solve(ys, c, r);
    return (double)(c[1] / hs);
}
static SlowFit slow_fit(const std::vector<long double>& t, const std::vector<long double>& y, int nharm,
                        const std::vector<double>& w_given, double tau, int nboot) {
    SlowFit F; const int n = (int)t.size(); F.n = n;
    if (n < 12) return F;
    const long double t0 = 0.5L * (t.front() + t.back()), hs = 0.5L * (t.back() - t.front());
    F.t_span = (double)(2 * hs);
    if (!(hs > 0)) return F;
    std::vector<double> ws = w_given;
    if (ws.empty() && nharm > 0) {
        const double wlo = 2 * M_PI * 0.2 / (double)(2 * hs), whi = 0.98 * M_PI / tau;
        for (int j = 0; j < nharm && whi > wlo; ++j) {
            const int NG = 1200;
            std::vector<double> grid(NG);
            for (int g = 0; g < NG; ++g) grid[g] = wlo * std::pow(whi / wlo, (double)g / (NG - 1));
            int gb = -1; long double best = std::numeric_limits<long double>::infinity();
            for (int g = 0; g < NG; ++g) {
                bool taken = false;   // не повторять уже найденные частоты
                for (double wo : ws) if (std::fabs(grid[g] / wo - 1) < 2e-3) taken = true;
                if (taken) continue;
                std::vector<double> wt = ws; wt.push_back(grid[g]);
                const long double r = slow_rss(t, y, t0, hs, wt);
                if (r < best) { best = r; gb = g; }
            }
            if (gb < 0) break;
            double lo = grid[std::max(0, gb - 1)], hi = grid[std::min(NG - 1, gb + 1)];
            const double gr = 0.5 * (std::sqrt(5.0) - 1);
            double x1 = hi - gr * (hi - lo), x2 = lo + gr * (hi - lo);
            auto fw = [&](double wv) { std::vector<double> wt = ws; wt.push_back(wv); return slow_rss(t, y, t0, hs, wt); };
            long double f1 = fw(x1), f2 = fw(x2);
            for (int it = 0; it < 60; ++it) {
                if (f1 < f2) { hi = x2; x2 = x1; f2 = f1; x1 = hi - gr * (hi - lo); f1 = fw(x1); }
                else         { lo = x1; x1 = x2; f1 = f2; x2 = lo + gr * (hi - lo); f2 = fw(x2); }
            }
            ws.push_back(0.5 * (lo + hi));
        }
    }
    std::vector<std::vector<long double>> X; slow_design(t, t0, hs, ws, X);
    QRFit qr; if (!qr.factor(X)) return F;
    std::vector<long double> c, r; qr.solve(y, c, r);
    F.p = qr.p; F.w = ws;
    for (size_t j = 0; j < ws.size(); ++j) F.amp.push_back((double)std::hypot(c[2 + 2 * j], c[3 + 2 * j]));
    F.b = (double)(c[1] / hs);
    long double rss = 0, mx = 0, r01 = 0;
    for (int k = 0; k < n; ++k) { rss += r[k] * r[k]; mx = std::max(mx, (long double)std::fabs(r[k])); if (k) r01 += r[k] * r[k - 1]; }
    F.rms = (double)std::sqrt(rss / n); F.maxres = (double)mx;
    const long double s2 = (n > F.p) ? rss / (n - F.p) : 0.0L;
    F.se_ols = (double)(std::sqrt(s2 * qr.inv_diag(1)) / hs);
    double rho = (rss > 0) ? (double)(r01 / rss) : 0.0;
    rho = std::max(-0.999, std::min(0.999, rho)); F.rho = rho;
    F.se_ar1 = F.se_ols * std::sqrt((1 + rho) / (1 - rho));
    {   // время корреляции остатков: первый лаг с АКФ < 1/e (не дальше n/4)
        int lag_e = std::max(1, n / 4);
        for (int lag = 1; lag <= n / 4 && rss > 0; ++lag) {
            long double sl = 0; for (int k = lag; k < n; ++k) sl += r[k] * r[k - lag];
            if (sl / rss < std::exp(-1.0L)) { lag_e = lag; break; }
        }
        F.acf_lag = lag_e;
    }
    {   // систематика окна: наклон без первой и без последней четверти записи (w фиксированы)
        const double b1 = slope_fixed(t, y, ws, (size_t)(n / 4), (size_t)n), b2 = slope_fixed(t, y, ws, 0, (size_t)(n - n / 4));
        double sy = 0; bool any = false;
        if (std::isfinite(b1)) { sy = std::max(sy, std::fabs(b1 - F.b)); any = true; }
        if (std::isfinite(b2)) { sy = std::max(sy, std::fabs(b2 - F.b)); any = true; }
        F.se_sys = any ? sy : NaN;
    }
    if (nboot > 0) {   // блочный бутстрэп остатков, ω фиксированы (QR переиспользуется); блок = 2 времени корреляции
        int L = std::max((int)std::ceil(std::cbrt((double)n)), 2 * F.acf_lag);
        L = std::max(1, std::min(L, n / 4));
        F.boot_L = L; F.n_boot = nboot;
        std::mt19937_64 rng(20261129ULL);
        std::vector<long double> yhat(n), ys(n), cs, rs;
        for (int k = 0; k < n; ++k) yhat[k] = y[k] - r[k];
        long double sb = 0, sbb = 0;
        for (int bi = 0; bi < nboot; ++bi) {
            int filled = 0;
            while (filled < n) {
                const int s0 = (int)(rng() % (uint64_t)(n - L + 1));
                for (int q = 0; q < L && filled < n; ++q, ++filled) ys[filled] = yhat[filled] + r[s0 + q];
            }
            qr.solve(ys, cs, rs);
            const long double bb = cs[1] / hs;
            sb += bb; sbb += bb * bb;
        }
        const long double mb = sb / nboot;
        F.se_boot = (nboot > 1) ? (double)std::sqrt(std::max((long double)0, (sbb - nboot * mb * mb) / (nboot - 1))) : NaN;
    }
    F.ok = true;
    return F;
}
// periods.csv -> заголовок и столбцы (NaN/«nan» читаются как NaN)
static bool read_periods_csv(const fs::path& p, std::vector<std::string>& head, std::vector<std::vector<double>>& cols) {
    std::ifstream in(p.string());
    std::string line;
    if (!in || !std::getline(in, line)) return false;
    head.clear();
    { std::istringstream ss(line); std::string h; while (std::getline(ss, h, ',')) head.push_back(trim(h)); }
    cols.assign(head.size(), std::vector<double>());
    std::vector<std::string> parts;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        parts.clear();
        std::istringstream ss(line); std::string v;
        while (std::getline(ss, v, ',')) parts.push_back(v);
        if (parts.size() != head.size()) continue;
        for (size_t j = 0; j < parts.size(); ++j) cols[j].push_back(std::strtod(parts[j].c_str(), nullptr));
    }
    return true;
}

static const char CK_MAGIC[8] = {'M', 'D', 'C', 'K', 'P', 'T', '0', '1'};

static void write_checkpoint(const fs::path& path, const std::string& sig, RunState& R,
                             const MenDriveSim& sim, FILE* fper, FILE* fts,
                             GapState* gs = nullptr, FILE* fpul = nullptr, const UFState* ufs = nullptr) {
    if (fper) { fflush(fper); R.per_bytes = (uint64_t)ftell(fper); }
    if (fts)  { fflush(fts);  R.ts_bytes = (uint64_t)ftell(fts); }
    if (gs && fpul) { fflush(fpul); gs->pul_bytes = (uint64_t)ftell(fpul); }   // PULSE
    const fs::path tmp = path.string() + ".tmp";
    FILE* f = fopen(tmp.string().c_str(), "wb");
    if (!f) { fprintf(stderr, "ВНИМАНИЕ: не удалось записать чекпойнт %s\n", tmp.string().c_str()); return; }
    uint32_t ld = sizeof(long double);
    uint64_t n = sig.size();
    bool ok = fwrite(CK_MAGIC, 1, 8, f) == 8 && ck_write_pod(f, ld) && ck_write_pod(f, n)
              && fwrite(sig.data(), 1, sig.size(), f) == sig.size() && ck_write_pod(f, R.omega)
              && save_run(f, R) && sim.save_state(f);
    if (ok && gs) ok = save_gap(f, *gs);   // GAP: блок в конце (старые версии его не читают)
    if (ok && gs && ufs) ok = save_uf(f, *ufs);   // USERFORCE: блок 'UFRC' после 'GAPD' (только при user_force=1)
    ok = (fclose(f) == 0) && ok;
    if (!ok) { fprintf(stderr, "ВНИМАНИЕ: ошибка записи чекпойнта (диск полон?)\n"); return; }
    std::error_code ec;
    fs::rename(tmp, path, ec);   // атомарная замена: старый чекпойнт цел до успешной записи нового
    if (ec) fprintf(stderr, "ВНИМАНИЕ: не удалось переименовать чекпойнт: %s\n", ec.message().c_str());
}

// Читает omega и проверяет подпись конфига; остальное -- read_checkpoint_rest().
static FILE* open_checkpoint(const fs::path& path, const Config& c, double& omega) {
    FILE* f = fopen(path.string().c_str(), "rb");
    if (!f) return nullptr;
    char mg[8]; uint32_t ld = 0; uint64_t n = 0;
    if (fread(mg, 1, 8, f) != 8 || std::memcmp(mg, CK_MAGIC, 8) != 0 || !ck_read_pod(f, ld) || ld != sizeof(long double)
        || !ck_read_pod(f, n) || n > (1u << 20)) {
        fclose(f); throw std::runtime_error("чекпойнт повреждён или с другой платформы: " + path.string());
    }
    std::string sig(n, '\0');
    if (fread(&sig[0], 1, n, f) != n || !ck_read_pod(f, omega)) { fclose(f); throw std::runtime_error("чекпойнт обрезан"); }
    const std::string cur = c.signature();
    if (sig != cur) {
        fprintf(stderr, "Конфигурация отличается от сохранённой в чекпойнте:\n");
        std::istringstream a(sig), b(cur); std::string la, lb;
        while (std::getline(a, la) && std::getline(b, lb)) if (la != lb) fprintf(stderr, "   было: %s   стало: %s\n", la.c_str(), lb.c_str());
        if (c.i("force_resume") != 1) {
            fclose(f);
            throw std::runtime_error("продолжение невозможно (верните прежние параметры или force_resume=1)");
        }
        fprintf(stderr, "force_resume=1: продолжаю, несмотря на различия\n");
    }
    return f;
}

// ============================================================================
// FIELDS: экспорт профилей полей по x для сверки с линейными моделями MenDrive_qnm*.ipynb
// ============================================================================
// Все величины выводятся на A-сетке xA[i] = -(a+h_l) + i*dx (узлы E), x -- в единицах кода с тем же
// началом, что в ноутбуках (центр вакуумного зазора; стенки x = -a и x = +a), x_cm = x*length_unit_cm.
// Величины H-типа (B-сетка) интерполируются в узлы: (F[i-1]+F[i])/2, на концах -- ближайшая ячейка.
// Истинные моменты отсчёта после шага (схема Йи): E -- t; H, M, B -- t + dt/2; токи j -- t - dt.
// Гармоники (накопление на лету, без хранения ряда):
//     F~_n(x) = (c_n/T_rec) * sum_k F(x, tau_k) exp(+s i n w tau_k) dt,  c_0 = 1, c_{n>0} = 2,
// s = +1 при time_convention=minus (F = Re[F~ exp(-i n w t)] -- конвенция ноутбуков), s = -1 при plus;
// tau_k -- истинное время отсчёта каждой величины (фазовые поправки dt/2 и dt учитываются точно).
// Квадратичные величины (w, Sx, Txx) считаются с H, центрированным по времени: (H^{n+1/2}+H^{n-1/2})/2.
//   w   = (eps E^2 + H.B)/(8 pi)          -- плотность энергии (линейное приближение)
//   Sx  = (Ey Hz - Ez Hy)/(4 pi)          -- поток Пойнтинга (c = 1)
//   Txx = (Ey^2+Ez^2+Hy^2+Hz^2)/(8 pi)    -- как Txx_at() ядра (= -sigma_xx, давление; в вакууме = w)
enum { FQ_EY, FQ_EZ, FQ_HY, FQ_HZ, FQ_MX, FQ_MY, FQ_MZ, FQ_BY, FQ_BZ, FQ_JEY, FQ_JEZ, FQ_JMY, FQ_JMZ,
       FQ_W, FQ_SX, FQ_TXX, FQ_COUNT };
static const char* FQ_NAMES[FQ_COUNT] = {"Ey", "Ez", "Hy", "Hz", "Mx", "My", "Mz", "By", "Bz",
                                          "je_y", "je_z", "jm_y", "jm_z", "w", "Sx", "Txx"};
static const int FQ_TCLASS[FQ_COUNT] = {0, 0, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 0, 0, 0};  // 0: t, 1: t+dt/2, 2: t-dt

static std::vector<double> parse_list(const std::string& v, const char* what) {
    std::vector<double> out;
    std::string cur;
    std::istringstream ss(v);
    while (std::getline(ss, cur, ',')) {
        cur = trim(cur);
        if (cur.empty()) continue;
        char* end = nullptr;
        double x = std::strtod(cur.c_str(), &end);
        if (end == cur.c_str() || *end != '\0') throw std::runtime_error(std::string(what) + ": не число '" + cur + "'");
        out.push_back(x);
    }
    return out;
}

struct FieldsExport {
    bool snap_on = false, harm_on = false, harm_valid = true;
    std::vector<double> phases;            // доли периода, [0,1)
    long long snap_every = 0, snap_from = 0, p_last = -1;
    std::vector<int> harm;                 // номера гармоник
    int64_t harm_start = 0, harm_count = 0;
    double sgn = 1.0;                      // s: +1 (minus), -1 (plus)
    bool norm_src = false;
    int every_x = 1;
    double omega = 0, T = 0, dt = 0, amp = 0, x_unit = 1, a_geom = 0;
    std::string fsig, exc_name, pol_name;
    std::vector<std::vector<double>> acc_re, acc_im;   // [h*FQ_COUNT + q][i]
    std::vector<std::vector<double>> q;                // текущие значения [q][i]
    std::vector<long double> Mx, My, Mz;               // буферы
    FILE* fsnap = nullptr;
    uint64_t snap_bytes = 0;
    fs::path snap_path, ck_path;

    void init(const Config& c, const MenDriveSim& sim, const RunState& R, const fs::path& out_dir) {
        phases = parse_list(c.s("fields_snap_phases"), "fields_snap_phases");
        for (double& p : phases) { p = p - std::floor(p); }
        std::sort(phases.begin(), phases.end());
        snap_on = !phases.empty();
        snap_every = c.i("fields_snap_every_periods");
        const double sf = c.d("fields_snap_from_period");
        snap_from = (sf < 0) ? (long long)std::floor(c.d("record_from_period")) : (long long)std::floor(sf);
        for (double h : parse_list(c.s("fields_harm"), "fields_harm")) {
            if (h < 0 || h != std::floor(h)) throw std::runtime_error("fields_harm: нужны целые >= 0");
            harm.push_back((int)h);
        }
        harm_on = !harm.empty();
        const std::string tc = c.s("time_convention");
        if (tc != "minus" && tc != "plus") throw std::runtime_error("time_convention: minus | plus");
        sgn = (tc == "minus") ? 1.0 : -1.0;
        const std::string nm = c.s("fields_harm_normalize");
        if (nm != "none" && nm != "source") throw std::runtime_error("fields_harm_normalize: none | source");
        norm_src = (nm == "source");
        every_x = (int)std::max(1LL, c.i("fields_every_x"));
        omega = R.omega; T = R.T; dt = R.dt; amp = c.d("amp"); x_unit = c.d("length_unit_cm"); a_geom = (double)sim.a;
        exc_name = c.s("excitation_mode"); pol_name = c.s("polarization");
        fsig = c.fields_signature();
        const long long hp = c.i("fields_harm_periods");
        harm_start = (hp > 0) ? std::max<int64_t>(0, R.nsteps - (int64_t)hp * R.spp) : R.win_start;
        p_last = (long long)std::floor((double)R.nsteps * dt / T + 1e-12) - 1;
        if (harm_on) {
            acc_re.assign(harm.size() * FQ_COUNT, std::vector<double>(sim.N + 1, 0.0));
            acc_im.assign(harm.size() * FQ_COUNT, std::vector<double>(sim.N + 1, 0.0));
            if ((double)harm_start * dt < c.d("ramp_periods") * T)
                printf("[fields] ВНИМАНИЕ: накопление гармоник начинается до окончания разгона (ramp_periods)\n");
        }
        q.assign(FQ_COUNT, std::vector<double>(sim.N + 1, 0.0));
        snap_path = out_dir / "fields_snap.csv";
        ck_path = out_dir / "checkpoint_fields.bin";
        if (snap_on || harm_on)
            printf("[fields] снимки: %s; гармоники: %s (окно с шага %lld, %.1f периодов), time_convention=%s, normalize=%s\n",
                   snap_on ? c.s("fields_snap_phases").c_str() : "нет", harm_on ? c.s("fields_harm").c_str() : "нет",
                   (long long)harm_start, (double)(R.nsteps - harm_start) / (double)R.spp, tc.c_str(), nm.c_str());
    }

    static void head_cols(FILE* f) { for (int k = 0; k < FQ_COUNT; ++k) fprintf(f, ",%s", FQ_NAMES[k]); }

    void open_snap(bool append) {
        if (!snap_on) return;
        if (append && fs::exists(snap_path)) {
            std::error_code ec; fs::resize_file(snap_path, snap_bytes, ec);
            fsnap = fopen(snap_path.string().c_str(), "ab");
        } else {
            fsnap = fopen(snap_path.string().c_str(), "wb");
            if (fsnap) {
                fprintf(fsnap, "# MenDrive fields_snap: E, w, Sx, Txx -- в момент t; Hy,Hz,M,B -- t+dt/2; j -- t-dt "
                               "(x: центр зазора, стенки x=-a, x=+a; x_cm = x*length_unit_cm) omega0=%.12g a=%.12g dt=%.12g\n",
                        omega, a_geom, dt);
                fprintf(fsnap, "period,phase_target,phase,t,i,x,x_cm,region"); head_cols(fsnap); fputc('\n', fsnap);
            }
        }
        if (!fsnap) throw std::runtime_error("не удалось открыть " + snap_path.string());
    }

    void sample(const MenDriveSim& sim) {
        const int N = sim.N;
        sim.magnetization_B(Mx, My, Mz);
        auto toA = [N](const std::vector<long double>& b, int i) -> long double {
            if (i <= 0) return b[0];
            if (i >= N) return b[N - 1];
            return 0.5L * (b[i - 1] + b[i]);
        };
        for (int i = 0; i <= N; ++i) {
            const long double Ey = sim.Ey[i], Ez = sim.Ez[i];
            const long double Hy = toA(sim.Hy, i), Hz = toA(sim.Hz, i);
            // H^{n-1/2} лежит в буферах *_new после swap (неактивная пара -- нули)
            const long double Hyc = 0.5L * (Hy + toA(sim.Hy_new, i)), Hzc = 0.5L * (Hz + toA(sim.Hz_new, i));
            const long double mx = toA(Mx, i), my = toA(My, i), mz = toA(Mz, i);
            q[FQ_EY][i] = (double)Ey; q[FQ_EZ][i] = (double)Ez; q[FQ_HY][i] = (double)Hy; q[FQ_HZ][i] = (double)Hz;
            q[FQ_MX][i] = (double)mx; q[FQ_MY][i] = (double)my; q[FQ_MZ][i] = (double)mz;
            q[FQ_BY][i] = (double)(Hy + 4 * M_PI * my); q[FQ_BZ][i] = (double)(Hz + 4 * M_PI * mz);
            q[FQ_JEY][i] = (double)sim.j_e_y_A[i]; q[FQ_JEZ][i] = (double)sim.j_e_z_A[i];
            q[FQ_JMY][i] = (double)toA(sim.j_m_y_B, i); q[FQ_JMZ][i] = (double)toA(sim.j_m_z_B, i);
            q[FQ_W][i] = (double)((sim.eps_A[i] * (Ey * Ey + Ez * Ez) + Hyc * (Hyc + 4 * M_PI * my) + Hzc * (Hzc + 4 * M_PI * mz)) / (8 * M_PI));
            q[FQ_SX][i] = (double)((Ey * Hzc - Ez * Hyc) / (4 * M_PI));
            q[FQ_TXX][i] = (double)((Ey * Ey + Ez * Ez + Hyc * Hyc + Hzc * Hzc) / (8 * M_PI));
        }
    }

    static int region_of(const MenDriveSim& sim, int i) { return sim.leftA[i] ? -1 : (sim.rightA[i] ? 1 : 0); }

    // вызывается после КАЖДОГО шага n (sim.t = (n+1) dt)
    void on_step(int64_t n, const MenDriveSim& sim) {
        if (!snap_on && !harm_on) return;
        const double t = (double)sim.t, t_prev = t - dt;
        bool sampled = false;
        if (snap_on) {
            for (double ph : phases) {
                const double pf = std::floor(t / T - ph);
                if (pf < 0) continue;
                const long long p = (long long)pf;
                if (!((pf + ph) * T > t_prev)) continue;   // момент (p+ph)T попал в (t-dt, t]
                if (p < snap_from) continue;
                if (snap_every > 0) { if ((p - snap_from) % snap_every != 0) continue; }
                else if (p != p_last) continue;
                if (!sampled) { sample(sim); sampled = true; }
                const double phase = t / T - (double)p;
                for (int i = 0; i <= sim.N; i += every_x) write_snap_row(sim, p, ph, phase, t, i);
                if ((sim.N % every_x) != 0) write_snap_row(sim, p, ph, phase, t, sim.N);
            }
        }
        if (harm_on && harm_valid && n >= harm_start) {
            if (!sampled) { sample(sim); sampled = true; }
            for (size_t h = 0; h < harm.size(); ++h) {
                const double th = std::fmod(sgn * harm[h] * omega * t, 2 * M_PI);
                const double zr = std::cos(th), zi = std::sin(th);
                for (int k = 0; k < FQ_COUNT; ++k) {
                    std::vector<double>& ar = acc_re[h * FQ_COUNT + k];
                    std::vector<double>& ai = acc_im[h * FQ_COUNT + k];
                    const std::vector<double>& v = q[k];
                    for (int i = 0; i <= sim.N; ++i) { ar[i] += v[i] * zr; ai[i] += v[i] * zi; }
                }
            }
            harm_count++;
        }
    }

    void write_snap_row(const MenDriveSim& sim, long long p, double ph, double phase, double t, int i) {
        fprintf(fsnap, "%lld,%.6g,%.10g,%.12e,%d,%.12e,%.12e,%d", p, ph, phase, t, i, (double)sim.xA[i],
                (double)sim.xA[i] * x_unit, region_of(sim, i));
        for (int k = 0; k < FQ_COUNT; ++k) fprintf(fsnap, ",%.10e", q[k][i]);
        fputc('\n', fsnap);
    }

    // ---- чекпойнт экспорта (отдельный файл: формат checkpoint.bin не менялся) ----
    void save() {
        if (!snap_on && !harm_on) return;
        if (fsnap) { fflush(fsnap); snap_bytes = (uint64_t)ftell(fsnap); }
        const fs::path tmp = ck_path.string() + ".tmp";
        FILE* f = fopen(tmp.string().c_str(), "wb");
        if (!f) return;
        const char mg[8] = {'M', 'D', 'F', 'X', '0', '0', '0', '1'};
        uint64_t ns = fsig.size();
        int32_t hv = harm_valid ? 1 : 0;
        bool ok = fwrite(mg, 1, 8, f) == 8 && ck_write_pod(f, ns) && fwrite(fsig.data(), 1, ns, f) == ns
                  && ck_write_pod(f, harm_count) && ck_write_pod(f, snap_bytes) && ck_write_pod(f, hv);
        for (size_t k = 0; ok && k < acc_re.size(); ++k) ok = ck_write_vec(f, acc_re[k]) && ck_write_vec(f, acc_im[k]);
        ok = (fclose(f) == 0) && ok;
        if (ok) { std::error_code ec; fs::rename(tmp, ck_path, ec); }
    }
    // resume: true, если состояние экспорта восстановлено
    bool load(int64_t n_done) {
        if (!snap_on && !harm_on) return true;
        FILE* f = fopen(ck_path.string().c_str(), "rb");
        bool ok = false;
        if (f) {
            char mg[8]; uint64_t ns = 0; int32_t hv = 1;
            if (fread(mg, 1, 8, f) == 8 && std::memcmp(mg, "MDFX0001", 8) == 0 && ck_read_pod(f, ns) && ns < (1u << 20)) {
                std::string sg(ns, '\0');
                if (fread(&sg[0], 1, ns, f) == ns && sg == fsig && ck_read_pod(f, harm_count) && ck_read_pod(f, snap_bytes)
                    && ck_read_pod(f, hv)) {
                    ok = true;
                    for (size_t k = 0; ok && k < acc_re.size(); ++k) ok = ck_read_vec(f, acc_re[k]) && ck_read_vec(f, acc_im[k]);
                    harm_valid = (hv != 0);
                }
            }
            fclose(f);
        }
        if (!ok) {
            printf("[fields] ВНИМАНИЕ: нет совместимого checkpoint_fields.bin (другие параметры экспорта или старый чекпойнт)\n");
            for (auto& v : acc_re) std::fill(v.begin(), v.end(), 0.0);
            for (auto& v : acc_im) std::fill(v.begin(), v.end(), 0.0);
            harm_count = 0; snap_bytes = 0;
            if (harm_on && n_done > harm_start) {
                harm_valid = false;
                printf("[fields] окно гармоник уже началось -> гармоники в этом прогоне НЕ будут записаны\n");
            }
            open_snap(false);
            return false;
        }
        open_snap(true);
        return true;
    }

    void finish(const MenDriveSim& sim, const fs::path& out_dir) {
        if (fsnap) { fclose(fsnap); fsnap = nullptr; printf("[fields] снимки: %s\n", snap_path.string().c_str()); }
        if (!harm_on) return;
        if (!harm_valid || harm_count == 0) { printf("[fields] гармоники не записаны (нет отсчётов)\n"); return; }
        const double T_rec = (double)harm_count * dt;
        for (size_t h = 0; h < harm.size(); ++h) {
            const int n = harm[h];
            const fs::path path = out_dir / ("fields_harm_n" + std::to_string(n) + ".csv");
            FILE* f = fopen(path.string().c_str(), "w");
            if (!f) continue;
            const double cn = (n == 0 ? 1.0 : 2.0) * dt / T_rec;
            // нормировка: j0 = i*s*amp -- комплексная амплитуда источника (sin(w t) = Re[i e^{-i w t}])
            std::complex<double> j0(0.0, sgn * amp);
            const bool do_norm = norm_src && n >= 1 && amp != 0;
            fprintf(f, "# MenDrive fields_harm: n=%d omega_n=%.12g omega0=%.12g T_rec=%.12g periods=%.3f samples=%lld "
                       "a=%.12g h_l=%.12g h_r=%.12g amp=%.12g\n",
                    n, n * omega, omega, T_rec, T_rec / T, (long long)harm_count,
                    (double)sim.a, (double)sim.h_l, (double)sim.h_r, amp);
            fprintf(f, "# time_convention=%s: F(x,t) = Re[F~(x) exp(%si n omega0 t)] (n=0: F~ = среднее)\n",
                    sgn > 0 ? "minus" : "plus", sgn > 0 ? "-" : "+");
            fprintf(f, "# normalize=%s%s; excitation_mode=%s; polarization=%s(%s); x: центр зазора, стенки x=-a,+a; "
                       "x_cm=x*%.6g\n", do_norm ? "source (F~/j0, j0=" : "none", do_norm ? (sgn > 0 ? "+i*amp)" : "-i*amp)") : "",
                    exc_name.c_str(), pol_name.c_str(), sim.upd_TE && sim.upd_TM ? "both" : (sim.upd_TE ? "TE" : "TM"), x_unit);
            fprintf(f, "n,omega_n,i,x,x_cm,region");
            for (int k = 0; k < FQ_COUNT; ++k) fprintf(f, ",%s_re,%s_im,%s_abs,%s_arg", FQ_NAMES[k], FQ_NAMES[k], FQ_NAMES[k], FQ_NAMES[k]);
            fputc('\n', f);
            // фазовые поправки на истинное время отсчёта
            std::complex<double> corr[3];
            corr[0] = 1.0;
            corr[1] = std::polar(1.0, sgn * n * omega * 0.5 * dt);
            corr[2] = std::polar(1.0, -sgn * n * omega * dt);
            for (int i = 0; i <= sim.N; ++i) {
                if (i % every_x != 0 && i != sim.N) continue;
                fprintf(f, "%d,%.12g,%d,%.12e,%.12e,%d", n, n * omega, i, (double)sim.xA[i], (double)sim.xA[i] * x_unit,
                        region_of(sim, i));
                for (int k = 0; k < FQ_COUNT; ++k) {
                    std::complex<double> v(acc_re[h * FQ_COUNT + k][i] * cn, acc_im[h * FQ_COUNT + k][i] * cn);
                    v *= corr[FQ_TCLASS[k]];
                    if (do_norm) v /= j0;
                    fprintf(f, ",%.12e,%.12e,%.12e,%.12e", v.real(), v.imag(), std::abs(v), std::arg(v));
                }
                fputc('\n', f);
            }
            fclose(f);
            printf("[fields] гармоника n=%d: %s\n", n, path.string().c_str());
        }
    }
};

static void print_usage() {
    printf("Использование: mendrive [-c файл.cfg] [ключ=значение ...] [--resume]\n\n");
    printf("  -c, --config F   прочитать параметры из файла (строки ключ=значение, # -- комментарий)\n");
    printf("  --resume         продолжить прогон из <out_dir>/checkpoint.bin (или недосчитанный скан)\n");
    printf("  -h, --help       эта справка\n\n");
    printf("Параметры применяются в порядке появления в командной строке.\n\n");
    printf("%-26s %-16s %s\n", "ключ", "по умолчанию", "описание");
    for (const auto& p : PARAMS) printf("%-26s %-16s %s\n", p.key, p.def, p.help);
}

// ============================================================================
// main
// ============================================================================
static int real_main(int argc, char** argv) {
    setvbuf(stdout, nullptr, _IOLBF, 0);   // построчный вывод (удобно с nohup/tee)
    Config cfg;
    bool resume = false;
    for (int k = 1; k < argc; ++k) {
        std::string a = argv[k];
        if (a == "-h" || a == "--help") { print_usage(); return 0; }
        else if (a == "--resume") resume = true;
        else if (a == "-c" || a == "--config") {
            if (k + 1 >= argc) throw std::runtime_error("после " + a + " нужен путь к файлу");
            cfg.load_file(argv[++k]);
        } else if (a.rfind("--config=", 0) == 0) cfg.load_file(a.substr(9));
        else if (a.find('=') != std::string::npos) {
            size_t eq = a.find('=');
            cfg.set(trim(a.substr(0, eq)), trim(a.substr(eq + 1)));
        } else throw std::runtime_error("непонятный аргумент '" + a + "' (см. --help)");
    }
    // ранняя проверка всех строковых кодов
    const int fm = ferrite_code(cfg); excitation_code(cfg); bias_code(cfg); pr2d_algo_code(cfg); polarization_code(cfg);
    if (cfg.s("ts_format") != "csv" && cfg.s("ts_format") != "bin") throw std::runtime_error("ts_format: csv | bin");
    const int threads = (int)std::max(1LL, cfg.i("threads"));

    const fs::path out_dir = cfg.s("out_dir");
    fs::create_directories(out_dir);
    { FILE* f = fopen((out_dir / "config_used.txt").string().c_str(), "w"); if (f) { cfg.dump(f); fclose(f); } }
    std::signal(SIGINT, on_signal);
    std::signal(SIGTERM, on_signal);

    const auto t_start = std::chrono::steady_clock::now();
    auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count(); };

    // ---------- главная модель и оценка памяти ----------
    auto sim = make_sim(cfg, threads, cfg.d("omega0"));   // SYNC: при period_sync=1 и omega0>0 -- dt = T/spp
    double dt = (double)sim->dt;                           // SYNC: может быть пересчитан после скана (см. ниже)
    const int probe_idx = (int)cfg.i("probe_idx");
    if (probe_idx < 0 || probe_idx >= sim->n_fer)
        throw std::runtime_error("probe_idx=" + std::to_string(probe_idx) + " вне [0, n_fer=" + std::to_string(sim->n_fer) + ")");
    const int gi = sim->probe_global_index(probe_idx);
    printf("[init] модель=%s, возбуждение=%s, N=%d, dx=%.6g, dt=%.6g, ячеек феррита n_fer=%d, потоков=%d\n",
           cfg.s("ferrite_model").c_str(), cfg.s("excitation_mode").c_str(), sim->N, (double)sim->dx, dt, sim->n_fer, threads);
    printf("[mode] %s\n", sim->mode_info().c_str());   // MODE
    // WAVE/GAP/PULSE
    const bool gap_on = cfg.i("gap_diag") != 0;
    const int tcorr = tensor_code(cfg);
    const bool pulse_on = cfg.i("src_cycles") > 0;
    const bool gap_any = gap_on || pulse_on;
    // USERFORCE
    const bool uf_on = cfg.i("user_force") != 0;
    const long double uf_s = (long double)cfg.d("user_force_jm_sign");
    const int uf_inc = (int)cfg.i("user_force_include_jump");
    const int uf_jt = jump_tensor_code(cfg);
    ramp_code(cfg);
    if (uf_on && !(uf_s == 1 || uf_s == -1)) throw std::runtime_error("user_force_jm_sign: 1 | -1");
    if (uf_on && uf_inc != 0 && uf_inc != 1) throw std::runtime_error("user_force_include_jump: 0 | 1");
    if (cfg.i("period_sync") != 0 && cfg.i("period_sync") != 1) throw std::runtime_error("period_sync: 0 | 1");
    if (cfg.i("gap_fit_nharm") < 0 || cfg.i("gap_fit_nharm") > 3) throw std::runtime_error("gap_fit_nharm: 0..3");
    if (cfg.i("gap_fit_boot") < 0) throw std::runtime_error("gap_fit_boot >= 0");
    if (sim->wf_custom)
        printf("[wave] src_waveform=%s%s, src_norm=%s, scale=%.6g -> rms=%.6g, peak=%.6g, mean=%.2e, src_edge=%g\n",
               cfg.s("src_waveform").c_str(), cfg.i("src_time_reverse") ? " (src_time_reverse=1)" : "",
               cfg.s("src_norm").c_str(), (double)sim->wf_scale, (double)sim->wf_rms, (double)sim->wf_peak,
               (double)sim->wf_mean, cfg.d("src_edge"));
    if (gap_any) {
        printf("[gap] узлы зазора iL=%d (x=%.8g), iR=%d (x=%.8g); ближайшие к -a/+a: %d, %d; точное тождество: %s\n",
               sim->gap_iL, (double)sim->xA[sim->gap_iL], sim->gap_iR, (double)sim->xA[sim->gap_iR],
               sim->iL_A, sim->iR_A, sim->gap_exact ? "да" : "НЕТ");
        if (!sim->gap_exact)
            printf("[gap] ВНИМАНИЕ: в зазоре есть невакуумные узлы (сигма, eps, источник) -> R_gap не обязан быть ~0\n");
        if (tcorr == TC_USER)
            printf("[gap] tensor_correction=user: хуки extra_stress_xx / extra_momentum_x -- заглушки (TODO), поправка = 0\n");
    }
    if (fm == Preisach2D) {
        const double ng = sim->pr2d->n_grid, pairs = ng * ng;
        printf("[init] Preisach2D: n_grid=%d, пар=%.0f, алгоритм=%s\n", sim->pr2d->n_grid, pairs, cfg.s("pr2d_algo").c_str());
        printf("[init]   память состояния: сейчас %s; в исходном коде было бы %s (int8) + %s (alpha/beta/weight)\n",
               fmt_bytes(sim->state_bytes()).c_str(), fmt_bytes(sim->n_fer * pairs).c_str(),
               fmt_bytes(3.0 * pairs * sizeof(long double)).c_str());
        if (cfg.i("n_grid") <= 0 && ng > 300)
            printf("[init]   ВНИМАНИЕ: n_grid взят из n_hyst_pr=%d (как в оригинале) -> n_grid^2 пар. Задайте n_grid явно.\n", (int)ng);
    } else {
        printf("[init] память состояния феррита: %s\n", fmt_bytes(sim->state_bytes()).c_str());
    }

    const fs::path ck_path = out_dir / "checkpoint.bin";
    RunState R;
    GapState gs;   // GAP/PULSE
    UFState ufs;   // USERFORCE
    double omega_res = NaN;
    FILE* ckf = nullptr;
    if (resume && fs::exists(ck_path)) {
        ckf = open_checkpoint(ck_path, cfg, omega_res);
        printf("[resume] найден чекпойнт, omega0=%.10g\n", omega_res);
    } else if (resume) {
        printf("[resume] чекпойнта нет -- начинаю сначала (готовые точки скана будут переиспользованы)\n");
    }

    // ---------- скан резонанса ----------
    if (!ckf) {
        if (cfg.d("omega0") > 0) {
            omega_res = cfg.d("omega0");
            printf("[scan] пропущен: omega0=%.10g задана явно\n", omega_res);
        } else {
            std::vector<double> freqs_wide = arange(cfg.d("scan_lo"), cfg.d("scan_hi"), cfg.d("scan_step"));
            if (freqs_wide.empty()) throw std::runtime_error("пустая сетка грубого скана");
            std::vector<double> resp_wide;
            if (!run_scan(cfg, "wide", freqs_wide, threads, out_dir, resume, resp_wide)) {
                printf("[scan] прервано; продолжить: тот же запуск с --resume\n"); return 130;
            }
            long long iw = nanargmax(resp_wide);
            if (iw < 0) throw std::runtime_error("грубый скан: все отклики NaN (модель «взрывается»)");
            const double omega_coarse = freqs_wide[(size_t)iw];
            printf("[main] Грубый скан: пик omega0~%.4g, %s\n", omega_coarse, fmt_dur(elapsed()).c_str());
            const double lo = std::max(freqs_wide[0], omega_coarse - cfg.d("fine_halfwidth"));
            const double hi = omega_coarse + cfg.d("fine_halfwidth");
            std::vector<double> freqs_fine = arange(lo, hi + 1e-9, cfg.d("fine_step"));
            std::vector<double> resp_fine;
            if (!run_scan(cfg, "fine", freqs_fine, threads, out_dir, resume, resp_fine)) {
                printf("[scan] прервано; продолжить: тот же запуск с --resume\n"); return 130;
            }
            long long ifn = nanargmax(resp_fine);
            omega_res = (ifn >= 0) ? freqs_fine[(size_t)ifn] : omega_coarse;
            printf("[main] Уточнённый резонанс: omega0=%.6g, %s\n", omega_res, fmt_dur(elapsed()).c_str());
            if (ifn == 0 || ifn == (long long)freqs_fine.size() - 1)
                printf("[main] ВНИМАНИЕ: максимум на краю окна уточняющего скана -- резонанс может быть вне окна!\n");
            if (iw == 0 || iw == (long long)freqs_wide.size() - 1)
                printf("[main] ВНИМАНИЕ: максимум на краю грубого скана -- расширьте scan_lo/scan_hi.\n");
            FILE* f = fopen((out_dir / "scan_result.txt").string().c_str(), "w");
            if (f) { fprintf(f, "omega_coarse=%.17g\nomega_res=%.17g\n", omega_coarse, omega_res); fclose(f); }
        }
    }

    // ---------- план длинного прогона ----------
    // SYNC: целое число шагов на период для найденной/заданной частоты (README §13.1)
    if (cfg.i("period_sync") != 0) {
        if (!(std::fabs(omega_res - cfg.d("omega0")) == 0.0)) { sim = make_sim(cfg, threads, omega_res); }
        dt = (double)sim->dt;
        const double T_ = 2 * M_PI / omega_res, dx_ = (double)sim->dx;
        printf("[sync] period_sync=1: dt=%.17g (dt_frac*dx=%.17g), T/dt=%.12f -> ровно %.0f шагов на период\n",
               dt, cfg.d("dt_frac") * dx_, T_ / dt, std::nearbyint(T_ / dt));
    } else {
        const double T_ = 2 * M_PI / omega_res, sppd = std::nearbyint(T_ / dt);
        if (gap_on && std::fabs(T_ / dt - sppd) > 1e-6)
            printf("[sync] ВНИМАНИЕ: T/dt=%.6f не целое -> период записи spp*dt != T, стробоскопический алиасинг 2*omega0 "
                   "с частотой %.4e (период %.0f периодов накачки) в G_gap, W_field, D_T; лечение: period_sync=1 (README §13.1)\n",
                   T_ / dt, 2 * omega_res * std::fabs(sppd * dt - T_) / (sppd * dt),
                   (std::fabs(sppd * dt - T_) > 0) ? (2 * M_PI / (2 * omega_res * std::fabs(sppd * dt - T_) / (sppd * dt))) / (sppd * dt) : 0.0);
    }
    if (uf_on) {   // USERFORCE
        sim->uf_setup(uf_jt);
        printf("[uf] user_force=1: вариант Б, знак j_m x D: %s, include_jump=%d, jump_tensor=%s; области: левая H[0,%d), правая H[%d,%d); "
               "грани E-узлы %d (x=%.6g), %d (x=%.6g)%s\n", uf_s > 0 ? "«−»" : "«+»", uf_inc, cfg.s("user_force_jump_tensor").c_str(),
               sim->gap_iL, sim->gap_iR, sim->N, sim->uf_fL, sim->uf_fL >= 0 ? (double)sim->xA[sim->uf_fL] : NaN,
               sim->uf_fR, sim->uf_fR >= 0 ? (double)sim->xA[sim->uf_fR] : NaN,
               sim->gap_exact ? "" : "; ВНИМАНИЕ: gap_exact=0 -> R_M не обязан быть ~0");
    }
    plan_run(cfg, omega_res, dt, R);
    const std::string sig = cfg.signature();
    const bool binary_ts = cfg.s("ts_format") == "bin";
    const long long ts_every = cfg.i("ts_every");
    const fs::path per_path = out_dir / "periods.csv";
    const fs::path ts_path = out_dir / (binary_ts ? "timeseries.bin" : "timeseries.csv");
    FILE* fper = nullptr; FILE* fts = nullptr;
    const fs::path pul_path = out_dir / "pulses.csv";   // PULSE
    FILE* fpul = nullptr;
    if (ckf) {
        const RunState planned = R;
        bool ok = load_run(ckf, R) && sim->load_state(ckf);
        const bool gap_ck = ok && load_gap(ckf, gs);   // GAP: блок есть только в чекпойнтах новой версии
        const bool uf_ck = gap_ck && uf_on && load_uf(ckf, ufs);   // USERFORCE: блок 'UFRC' после 'GAPD'
        fclose(ckf); ckf = nullptr;
        if (ok && !gap_ck) {
            gs = GapState();
            if (gap_any) printf("[resume] GAP: чекпойнт без GAP-блока -> текущий период/окно/цикл диагностики = NaN\n");
        }
        if (ok && uf_on && !uf_ck) {
            ufs = UFState();
            printf("[resume] USERFORCE: чекпойнт без блока UFRC -> текущий период/окно user_force = NaN\n");
        }
        if (!ok || R.nsteps != planned.nsteps || R.spp != planned.spp || R.n_use != planned.n_use)
            throw std::runtime_error("чекпойнт не соответствует конфигурации/версии программы");
        std::error_code ec;
        if (fs::exists(per_path)) fs::resize_file(per_path, R.per_bytes, ec);
        if (ts_every > 0 && fs::exists(ts_path)) fs::resize_file(ts_path, R.ts_bytes, ec);
        fper = fopen(per_path.string().c_str(), "ab");
        if (ts_every > 0) fts = fopen(ts_path.string().c_str(), "ab");
        if (pulse_on) {   // PULSE
            const bool pex = gap_ck && fs::exists(pul_path);
            if (pex) fs::resize_file(pul_path, gs.pul_bytes, ec);
            fpul = fopen(pul_path.string().c_str(), pex ? "ab" : "wb");
            if (fpul && !pex) fprintf(fpul, "%s\n", PUL_COLS);
        }
        printf("[resume] продолжаю с шага %" PRId64 "/%" PRId64 " (период %.1f)\n", R.n_done, R.nsteps,
               (double)R.n_done / (double)R.spp);
    } else {
        fper = fopen(per_path.string().c_str(), "wb");
        if (fper) fprintf(fper, "block,t_end,dTxx,P,P_src,Pdiss,P_num,Hn_min,Hn_max,W_field,cum_dTxx_over_P,cum_dTxx_over_Psrc%s%s\n",
                          gap_on ? GAP_COLS : "", uf_on ? UF_COLS : "");   // GAP: при gap_diag=1; USERFORCE: при user_force=1
        if (pulse_on) { fpul = fopen(pul_path.string().c_str(), "wb"); if (fpul) fprintf(fpul, "%s\n", PUL_COLS); }
        if (ts_every > 0) {
            fts = fopen(ts_path.string().c_str(), "wb");
            const char* cols = "t,dTxx,Hn,P,P_src,Pdiss,Pe,Pm_wall,Pmag,P_num,Mx,My,Mz,HzJA,MzJA,W_field";
            if (fts && !binary_ts) fprintf(fts, "%s\n", cols);
            if (binary_ts) { FILE* f = fopen((out_dir / "ts_columns.txt").string().c_str(), "w"); if (f) { fprintf(f, "%s\n", cols); fclose(f); } }
        }
    }
    if (pulse_on && !fpul) throw std::runtime_error("не открыть " + pul_path.string());
    if (!fper || (ts_every > 0 && !fts)) throw std::runtime_error("не удалось открыть выходные файлы в " + out_dir.string());
    // FIELDS: экспорт профилей (снимки и гармоники); состояние -- в checkpoint_fields.bin
    FieldsExport fx;
    fx.init(cfg, *sim, R, out_dir);
    if (R.n_done > 0) fx.load(R.n_done); else fx.open_snap(false);

    {
        const double ts_rows = (ts_every > 0) ? (double)(R.nsteps - R.ts_from) / (double)ts_every : 0.0;
        const double mem_now = sim->state_bytes() + 16.0 * (sim->N + 1) * sizeof(long double)
                               + 2.0 * R.spp * 8 + 5.0 * R.fft_w.size() * 8;
        const double mem_nb = (double)R.n_rec * 8.0 * 13 + (double)R.n_rec * 8.0 * 4;
        printf("[run] omega0=%.10g, T=%.6g, шагов=%" PRId64 ", шагов/период=%" PRId64 ", запись с шага %" PRId64
               " (%" PRId64 " точек), окно средних=%" PRId64 " шагов (%.0f периодов)\n",
               R.omega, R.T, R.nsteps, R.spp, R.record_start, R.n_rec, R.n_use, (double)R.n_use / R.spp);
        printf("[run] память: ~%s в этой программе; ноутбук держал бы ~%s буферов записи+FFT\n",
               fmt_bytes(mem_now).c_str(), fmt_bytes(mem_nb).c_str());
        printf("[run] временной ряд: ~%.0f строк -> %s\n", ts_rows, ts_path.string().c_str());
    }

    // ---------- длинный прогон ----------
    const double amp = cfg.d("amp"), ramp = cfg.d("ramp_periods");
    long long pe = cfg.i("progress_every_periods");
    if (pe <= 0) pe = std::max(1LL, (long long)(cfg.d("n_periods_total") / 100.0));
    const int64_t progress_steps = std::max<int64_t>(1, (int64_t)pe * R.spp);
    const int64_t ck_steps = std::max<int64_t>(1, std::max(1LL, cfg.i("checkpoint_every_periods")) * R.spp);
    const double ck_sec = cfg.d("checkpoint_every_sec");
    const bool loop_from_JA = (fm == Hybrid);
    // PULSE: длина цикла в шагах (границы циклов -- от t = 0)
    const long long src_cycles = cfg.i("src_cycles");
    const int64_t cyc_steps = pulse_on
        ? std::max<int64_t>(1, (int64_t)std::nearbyint((cfg.d("src_on_periods") + cfg.d("src_off_periods")) * R.T / R.dt)) : 0;
    if (pulse_on)
        printf("[pulse] цикл: накачка %g + пауза %g периодов = %" PRId64 " шагов, циклов накачки %lld; фронт %g периода;"
               " всего циклов в прогоне %.2f -> pulses.csv\n",
               cfg.d("src_on_periods"), cfg.d("src_off_periods"), cyc_steps, src_cycles, cfg.d("src_pulse_edge"),
               (double)R.nsteps / (double)cyc_steps);
    double last_gap[2] = {NaN, NaN};   // GAP: D_T и |R|/scale последнего периода
    const int64_t n_session0 = R.n_done;
    double last_ck = elapsed();
    const double t_loop0 = last_ck;
    double last_blk[5] = {NaN, NaN, NaN, NaN, NaN};   // dTxx, P_src, Pdiss, P_num, max|Hn|
    const double dt_d = R.dt;
    // поворот фазора ДПФ за один шаг: exp(-i w dt)
    std::vector<double> rot_r(R.fft_w.size()), rot_i(R.fft_w.size());
    for (size_t m = 0; m < R.fft_w.size(); ++m) {
        rot_r[m] = std::cos(R.fft_w[m] * dt_d); rot_i[m] = -std::sin(R.fft_w[m] * dt_d);
    }

    for (int64_t n = R.n_done; n < R.nsteps; ++n) {
        // GAP/PULSE: импульс поля в зазоре G^n (E^n, H^{n+1/2}) ДО шага -- на началах периода/окна/цикла
        if (gap_any) {
            const bool blk0 = gap_on && n >= R.record_start && R.b_count == 0;
            const bool win0 = gap_on && n == R.win_start;
            const bool cyc0 = pulse_on && (n % cyc_steps) == 0;
            if (blk0 || win0 || cyc0) {
                const long double g0 = sim->gap_momentum(), gx0 = sim->gap_extra_momentum(tcorr);
                if (blk0) { gs.G_blk0 = g0; gs.Gx_blk0 = gx0; gs.blk_valid = 1; gs.b_DT = KahanL(); gs.b_DTc = KahanL(); gs.b_sc = KahanL(); }
                if (win0) { gs.G_win0 = g0; gs.Gx_win0 = gx0; gs.win_valid = 1; gs.w_DT = KahanL(); gs.w_DTc = KahanL(); gs.w_sc = KahanL(); }
                if (cyc0) {
                    gs.G_cyc0 = g0; gs.Gx_cyc0 = gx0; gs.cyc_valid = 1;
                    gs.c_imp = KahanL(); gs.c_imp_old = KahanL(); gs.c_impc = KahanL(); gs.c_sc = KahanL();
                    gs.c_Esrc = KahanL(); gs.c_Ediss = KahanL(); gs.c_Enum = KahanL();
                }
            }
        }
        // USERFORCE: M^{n+1/2} и импульсы тел G_L, G_R до шага (на начале периода/окна)
        if (uf_on) {
            long double g0L = 0, g0g = 0, g0R = 0;
            sim->uf_pre(g0L, g0g, g0R);
            if (n >= R.record_start && R.b_count == 0) {
                ufs.Gb_blk0 = g0L + g0R; ufs.blk_valid = 1;
                for (int q = 0; q < UF_NACC; ++q) ufs.b[q] = KahanL();
            }
            if (n == R.win_start) {
                ufs.Gb_win0 = g0L + g0R; ufs.win_valid = 1;
                for (int q = 0; q < UF_NACC; ++q) ufs.w[q] = KahanL();
            }
        }
        const double P_step = (double)sim->step_once(R.omega, amp, ramp, R.T);
        long double ufv[UF_NACC] = {0};          // USERFORCE: вклады этого шага
        long double ufG1L = 0, ufG1g = 0, ufG1R = 0;
        if (uf_on) {
            UFSide uL, uR;
            sim->uf_post(uL, uR, ufG1L, ufG1g, ufG1R);
            uf_combine(uL, uR, uf_s, uf_inc, ufv);
            const long double TR = sim->gap_flux(sim->gap_iR), TL = sim->gap_flux(sim->gap_iL);
            ufv[UF_DT] = TR - TL;
            ufv[UF_SC] = std::fabs(ufv[UF_ML]) + std::fabs(ufv[UF_MR]) + std::fabs(TR) + std::fabs(TL);
        }
        // GAP: поток импульса через границы зазора за этот шаг (точное дискретное T^Y, README §12.2)
        long double gT = 0, gTc = 0, gS = 0;
        if (gap_any) {
            const long double TR = sim->gap_flux(sim->gap_iR), TL = sim->gap_flux(sim->gap_iL);
            gT = TR - TL; gS = std::fabs(TR) + std::fabs(TL);
            gTc = (tcorr == TC_NONE) ? gT
                  : gT + sim->gap_extra_T(sim->gap_iR, +1, tcorr) - sim->gap_extra_T(sim->gap_iL, -1, tcorr);
        }
        if (pulse_on) {   // PULSE: интегралы по циклу накачка -> затухание
            const long double dtl = sim->dt;
            const long double dT_old = sim->Txx_at(sim->iR_A) - sim->Txx_at(sim->iL_A);
            gs.c_imp.add(gT * dtl); gs.c_imp_old.add(dT_old * dtl); gs.c_impc.add(gTc * dtl); gs.c_sc.add(gS * dtl);
            gs.c_Esrc.add((long double)P_step * dtl); gs.c_Ediss.add(sim->dissipated_power_density() * dtl);
            gs.c_Enum.add(sim->p_num_residual * dtl);
            if (((n + 1) % cyc_steps) == 0) {
                const long double G1 = sim->gap_momentum(), Gx1 = sim->gap_extra_momentum(tcorr);
                const bool v = gs.cyc_valid != 0;
                const long double imp = gs.c_imp.s, dG = G1 - gs.G_cyc0, Rimp = imp + dG;   // тождество: imp = -dG
                const long double impc = gs.c_impc.s, dGc = (G1 + Gx1) - (gs.G_cyc0 + gs.Gx_cyc0);
                const long double Rrel = (gs.c_sc.s > 0) ? std::fabs(Rimp) / gs.c_sc.s : 0.0L;
                const int src_on = (gs.cycles_done < (int64_t)src_cycles) ? 1 : 0;
                if (v) {
                    gs.cum_imp.add(imp); gs.cum_imp_old.add(gs.c_imp_old.s); gs.cum_dG.add(dG);
                    gs.Rimp_rel_max = std::max(gs.Rimp_rel_max, Rrel);
                    if (src_on) {
                        gs.src_n++; gs.src_imp.add(imp); gs.src_imp_old.add(gs.c_imp_old.s); gs.src_dG.add(dG);
                        gs.src_R.add(Rimp); gs.src_impc.add(impc); gs.src_Esrc.add(gs.c_Esrc.s); gs.src_Ediss.add(gs.c_Ediss.s);
                    }
                }
                auto V = [&](long double x) { return v ? (double)x : NaN; };
                const double nskj = (v && std::fabs(gs.c_Esrc.s) > 1e-300L) ? (double)(1e5L * imp / (C_LIGHT * gs.c_Esrc.s)) : NaN;
                fprintf(fpul, "%" PRId64 ",%.10e,%d,%d,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                        gs.cycles_done, (double)sim->t, src_on, v ? 1 : 0, V(imp), V(gs.c_imp_old.s), V(dG), V(Rimp), V(Rrel),
                        V(impc), V(dGc), V(impc + dGc), V(gs.c_Esrc.s), V(gs.c_Ediss.s), V(gs.c_Enum.s),
                        (double)sim->field_energy(), (double)G1, (double)gs.cum_imp.s, (double)gs.cum_imp_old.s, nskj);
                gs.cycles_done++; gs.cyc_valid = 0;
            }
        }
        if (n >= R.record_start) {
            const int64_t r = n - R.record_start;
            const double P = (double)(P_step / sim->dt);   // как out_P в mendrive_run (с ошибкой 1/dt)
            const double Psrc = P_step;                    // физическая мощность источника
            const double dTxx = (double)(sim->Txx_at(sim->iR_A) - sim->Txx_at(sim->iL_A));
            const double Pdiss = (double)sim->dissipated_power_density();
            long double pe_l, pm_l, pmag_l; sim->dissipated_power_parts(pe_l, pm_l, pmag_l);
            const double Pnum = (double)sim->p_num_residual;
            const ProbeVals pv = probe_values(*sim, probe_idx, gi);
            if (n >= R.win_start) {
                R.w_dTxx.add(dTxx); R.w_P.add(P); R.w_Psrc.add(Psrc); R.w_Pdiss.add(Pdiss);
                R.w_Pe.add((double)pe_l); R.w_Pm.add((double)pm_l); R.w_Pmag.add((double)pmag_l); R.w_Pnum.add(Pnum);
                R.w_count++;
                if (gap_on) { gs.w_DT.add(gT); gs.w_DTc.add(gTc); gs.w_sc.add(gS); }   // GAP
                if (uf_on) for (int q = 0; q < UF_NACC; ++q) ufs.w[q].add(ufv[q]);   // USERFORCE
                R.w_Hmin = std::min(R.w_Hmin, pv.Hn); R.w_Hmax = std::max(R.w_Hmax, pv.Hn);
            }
            // блок = период записи
            R.b_dTxx.add(dTxx); R.b_P.add(P); R.b_Psrc.add(Psrc); R.b_Pdiss.add(Pdiss); R.b_Pnum.add(Pnum);
            R.b_Hmin = std::min(R.b_Hmin, pv.Hn); R.b_Hmax = std::max(R.b_Hmax, pv.Hn);
            if (gap_on) { gs.b_DT.add(gT); gs.b_DTc.add(gTc); gs.b_sc.add(gS); }   // GAP
            if (uf_on) for (int q = 0; q < UF_NACC; ++q) ufs.b[q].add(ufv[q]);    // USERFORCE
            if (++R.b_count == R.spp) {
                const double sp = (double)R.spp;
                const double mF = R.b_dTxx.s / sp, mP = R.b_P.s / sp, mPs = R.b_Psrc.s / sp;
                R.cum_F.add(mF); R.cum_P.add(mP); R.cum_Psrc.add(mPs);
                const double rP = (std::fabs(R.cum_P.s) > 1e-30) ? R.cum_F.s / R.cum_P.s : NaN;
                const double rPs = (std::fabs(R.cum_Psrc.s) > 1e-300) ? R.cum_F.s / R.cum_Psrc.s : NaN;
                fprintf(fper, "%" PRId64 ",%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.6e,%.6e,%.10e,%.10e,%.10e",
                        R.blocks_done, (double)sim->t, mF, mP, mPs, R.b_Pdiss.s / sp, R.b_Pnum.s / sp,
                        R.b_Hmin, R.b_Hmax, (double)sim->field_energy(), rP, rPs);
                if (gap_on) {   // GAP: тождество за период: D_T = <T^Y(iR)-T^Y(iL)>, D_g = -[G]/tau, R = D_T - D_g
                    const long double tau = (long double)R.spp * sim->dt;
                    const long double G1 = sim->gap_momentum(), Gx1 = sim->gap_extra_momentum(tcorr);
                    const bool v = gs.blk_valid != 0;
                    const long double DT = gs.b_DT.s / sp, Dg = -(G1 - gs.G_blk0) / tau, Rg = DT - Dg;
                    const long double sc = gs.b_sc.s / sp, Rrel = (sc > 0) ? std::fabs(Rg) / sc : 0.0L;
                    const long double DTc = gs.b_DTc.s / sp, Dgc = -((G1 + Gx1) - (gs.G_blk0 + gs.Gx_blk0)) / tau;
                    const double gv[9] = {(double)DT, (double)Dg, (double)Rg, (double)Rrel, (double)(mF - DT),
                                          (double)DTc, (double)Dgc, (double)(DTc - Dgc), (double)G1};
                    for (int q = 0; q < 9; ++q) fprintf(fper, ",%.10e", (v || q == 8) ? gv[q] : NaN);
                    if (v) { gs.Rrel_max = std::max(gs.Rrel_max, Rrel); last_gap[0] = gv[0]; last_gap[1] = gv[3]; }
                    gs.blk_valid = 0;
                }
                if (uf_on) {   // USERFORCE: средние за период; R_M = F_M_sum - D_T + d(G_L+G_R)/dt (точное тождество: 0)
                    const long double tau = (long double)R.spp * sim->dt;
                    const bool v = ufs.blk_valid != 0;
                    long double o[17];
                    for (int q = 0; q < UF_DT; ++q) o[q] = ufs.b[q].s / sp;
                    const long double DTf = ufs.b[UF_DT].s / sp, dGb = ((ufG1L + ufG1R) - ufs.Gb_blk0) / tau;
                    const long double RM = o[UF_MS] - DTf + dGb, scl = ufs.b[UF_SC].s / sp;
                    o[11] = DTf; o[12] = dGb; o[13] = RM; o[14] = (scl > 0) ? std::fabs(RM) / scl : 0.0L;
                    o[15] = ufG1L; o[16] = ufG1R;
                    for (int q = 0; q < 17; ++q) fprintf(fper, ",%.10e", (v || q >= 15) ? (double)o[q] : NaN);
                    if (v) ufs.Rrel_max = std::max(ufs.Rrel_max, o[14]);
                    ufs.blk_valid = 0;
                }
                fputc('\n', fper);
                last_blk[0] = mF; last_blk[1] = mPs; last_blk[2] = R.b_Pdiss.s / sp; last_blk[3] = R.b_Pnum.s / sp;
                last_blk[4] = std::max(std::fabs(R.b_Hmin), std::fabs(R.b_Hmax));
                R.blocks_done++;
                R.b_dTxx = Kahan(); R.b_P = Kahan(); R.b_Psrc = Kahan(); R.b_Pdiss = Kahan(); R.b_Pnum = Kahan();
                R.b_count = 0;
                R.b_Hmin = std::numeric_limits<double>::infinity(); R.b_Hmax = -std::numeric_limits<double>::infinity();
            }
            // последний период для петли: (Hn, My) или (HzJA, MzJA) для Hybrid -- как в ноутбуке
            R.ring_H[(size_t)R.ring_pos] = loop_from_JA ? pv.HzJA : pv.Hn;
            R.ring_M[(size_t)R.ring_pos] = loop_from_JA ? pv.MzJA : pv.My;
            R.ring_pos = (R.ring_pos + 1) % R.spp;
            R.ring_filled = std::min<int64_t>(R.spp, R.ring_filled + 1);
            // ДПФ: X(w) = sum_r hann(r) dTxx_r exp(-i w r dt) -- то же, что np.fft.rfft(dTxx*hanning) в узлах сетки
            if (!R.fft_w.empty()) {
                const double win = (R.n_rec > 1) ? 0.5 - 0.5 * std::cos(2 * M_PI * (double)r / (double)(R.n_rec - 1)) : 1.0;
                const double xw = dTxx * win;
                const size_t nb = R.fft_w.size();
                if ((r & 1023) == 0) {   // точный пересчёт фазора (без накопления ошибки вращения)
                    for (size_t m = 0; m < nb; ++m) {
                        const double th = std::fmod(R.fft_w[m] * dt_d * (double)r, 2 * M_PI);
                        R.fft_zr[m] = std::cos(th); R.fft_zi[m] = -std::sin(th);
                    }
                }
                for (size_t m = 0; m < nb; ++m) {
                    R.fft_re[m] += xw * R.fft_zr[m];
                    R.fft_im[m] += xw * R.fft_zi[m];
                    const double zr = R.fft_zr[m] * rot_r[m] - R.fft_zi[m] * rot_i[m];
                    const double zi = R.fft_zr[m] * rot_i[m] + R.fft_zi[m] * rot_r[m];
                    R.fft_zr[m] = zr; R.fft_zi[m] = zi;
                }
            }
            // временной ряд (прореженный, только хвост)
            if (fts && n >= R.ts_from && ((n - R.ts_from) % ts_every) == 0) {
                const double row[16] = {(double)sim->t, dTxx, pv.Hn, P, Psrc, Pdiss, (double)pe_l, (double)pm_l,
                                        (double)pmag_l, Pnum, pv.Mx, pv.My, pv.Mz, pv.HzJA, pv.MzJA,
                                        (double)sim->field_energy()};
                if (binary_ts) fwrite(row, sizeof(double), 16, fts);
                else {
                    for (int q = 0; q < 16; ++q) fprintf(fts, q ? ",%.10e" : "%.10e", row[q]);
                    fputc('\n', fts);
                }
            }
            R.rec_count++;
        }
        fx.on_step(n, *sim);   // FIELDS
        const bool finite = sim->fields_finite();
        R.n_done = n + 1;
        if (!finite) { R.blew_up = 1; printf("[run] ВНИМАНИЕ: поля стали нечисловыми (blew_up) на шаге %" PRId64 "\n", n); break; }

        if (R.n_done % progress_steps == 0) {
            const double el = elapsed();
            const double rate = (double)(R.n_done - n_session0) / std::max(1e-9, el - t_loop0);
            const double eta = (double)(R.nsteps - R.n_done) / std::max(1e-9, rate);
            printf("[run] период %.0f/%.0f (%.1f%%) | прошло %s | осталось ~%s | %.0f шаг/с | "
                   "посл. период: <dTxx>=%.4e <P_src>=%.4e <Pdiss>=%.4e <P_num>=%.4e max|Hn|=%.3g | RSS=%.0f МБ\n",
                   (double)R.n_done / R.spp, (double)R.nsteps / R.spp, 100.0 * R.n_done / R.nsteps,
                   fmt_dur(R.wall_prev + (el - last_ck)).c_str(), fmt_dur(eta).c_str(), rate,
                   last_blk[0], last_blk[1], last_blk[2], last_blk[3], last_blk[4], peak_rss_mb());
            if (gap_on) printf("[gap] период: D_T=%.4e  |R|/scale=%.2e\n", last_gap[0], last_gap[1]);   // GAP
        }
        const bool boundary = (R.n_done % R.spp) == 0;
        if (g_stop || (boundary && (R.n_done % ck_steps == 0 || elapsed() - last_ck >= ck_sec))) {
            const double el = elapsed();
            R.wall_prev += el - last_ck; last_ck = el;
            write_checkpoint(ck_path, sig, R, *sim, fper, fts, &gs, fpul, uf_on ? &ufs : nullptr);
            fx.save();   // FIELDS
            if (g_stop) {
                printf("[run] остановлено на шаге %" PRId64 ", чекпойнт записан. Продолжить: тот же запуск + --resume\n", R.n_done);
                fclose(fper); if (fts) fclose(fts); if (fpul) fclose(fpul);
                if (fx.fsnap) { fclose(fx.fsnap); fx.fsnap = nullptr; }
                return 130;
            }
        }
    }
    { const double el = elapsed(); R.wall_prev += el - last_ck; last_ck = el; }
    write_checkpoint(ck_path, sig, R, *sim, fper, fts, &gs, fpul, uf_on ? &ufs : nullptr);
    fx.save();   // FIELDS
    fclose(fper); if (fts) fclose(fts); if (fpul) fclose(fpul);
    fx.finish(*sim, out_dir);   // FIELDS: fields_harm_n*.csv

    // ---------- итоги (порт force_per_power / check_energy_balance / shoelace_area) ----------
    const double wc = (double)R.w_count;
    const double dTxx_avg = wc > 0 ? R.w_dTxx.s / wc : NaN;
    const double P_avg = wc > 0 ? R.w_P.s / wc : NaN;
    const double Psrc_avg = wc > 0 ? R.w_Psrc.s / wc : NaN;
    const double Pdiss_avg = wc > 0 ? R.w_Pdiss.s / wc : NaN;
    const double Pe_avg = wc > 0 ? R.w_Pe.s / wc : NaN, Pm_avg = wc > 0 ? R.w_Pm.s / wc : NaN;
    const double Pmag_avg = wc > 0 ? R.w_Pmag.s / wc : NaN, Pnum_avg = wc > 0 ? R.w_Pnum.s / wc : NaN;
    auto fpp = [&](double Pv, double& code, double& per_kW) {
        code = (std::fabs(Pv) > 1e-300) ? dTxx_avg / Pv : NaN;
        const double force_N = dTxx_avg * cfg.d("area_cm2") * 1e-5;
        const double power_kW = Pv * std::pow(cfg.d("length_unit_cm"), 2) / cfg.d("time_unit_s") * 1e-7 * 1e-3;
        per_kW = (std::fabs(power_kW) > 1e-300) ? force_N / power_kW : NaN;
    };
    double fpp_code, fpkw, fpp_code_src, fpkw_src;
    fpp(P_avg, fpp_code, fpkw);
    fpp(Psrc_avg, fpp_code_src, fpkw_src);
    auto rel = [](double x, double y) { return std::fabs(x - y) / std::max({std::fabs(x), std::fabs(y), 1e-300}); };
    const double rel_dif = rel(P_avg, Pdiss_avg);
    const double rel_src = rel(Psrc_avg, Pdiss_avg);
    const double rel_num = rel(Psrc_avg + Pnum_avg, Pdiss_avg);

    // петля гистерезиса за последний период
    double hyst_area = NaN;
    const int64_t nl = R.ring_filled;
    const bool loop_ok = (fm == JA || fm == Preisach || fm == Preisach2D) ? nl > 0 : (fm == Hybrid ? nl >= R.spp : false);
    {
        FILE* f = fopen((out_dir / "loop.csv").string().c_str(), "w");
        if (f) fprintf(f, "H,M,B\n");
        if (nl > 0) {
            const int64_t start = (R.ring_pos - nl + R.spp) % R.spp;
            double sacc = 0.0;
            for (int64_t q = 0; q < nl; ++q) {
                const size_t k0 = (size_t)((start + q) % R.spp), k1 = (size_t)((start + (q + 1) % nl) % R.spp);
                const double x0 = R.ring_H[k0], y0 = x0 + 4 * M_PI * R.ring_M[k0];
                const double x1 = R.ring_H[k1], y1 = x1 + 4 * M_PI * R.ring_M[k1];
                sacc += x0 * y1 - x1 * y0;
                if (f) fprintf(f, "%.10e,%.10e,%.10e\n", x0, R.ring_M[k0], y0);
            }
            if (loop_ok) hyst_area = 0.5 * std::fabs(sacc);
        }
        if (f) fclose(f);
    }
    // спектр
    {
        const long long K = cfg.i("fft_harmonics");
        FILE* fh = fopen((out_dir / "harmonics.csv").string().c_str(), "w");
        FILE* fs_ = fopen((out_dir / "spectrum.csv").string().c_str(), "w");
        if (fh) fprintf(fh, "k,omega,abs,phase\n");
        if (fs_) fprintf(fs_, "omega,abs\n");
        for (size_t m = 0; m < R.fft_w.size(); ++m) {
            const double ab = std::hypot(R.fft_re[m], R.fft_im[m]);
            if ((long long)m <= K) { if (fh) fprintf(fh, "%zu,%.10e,%.10e,%.10e\n", m, R.fft_w[m], ab, std::atan2(R.fft_im[m], R.fft_re[m])); }
            else if (fs_) fprintf(fs_, "%.10e,%.10e\n", R.fft_w[m], ab);
        }
        if (fh) fclose(fh);
        if (fs_) fclose(fs_);
    }

    const double total_wall = R.wall_prev;
    FILE* fsum = fopen((out_dir / "summary.txt").string().c_str(), "w");
    auto both = [&](const char* fmt, auto... args) {
        printf(fmt, args...);
        if (fsum) fprintf(fsum, fmt, args...);
    };
    both("# Итоги прогона MenDrive (main.cpp)\n");
    both("ferrite_model=%s\nexcitation_mode=%s\namp=%.10g\nN=%d\nn_fer=%d\n", cfg.s("ferrite_model").c_str(),
         cfg.s("excitation_mode").c_str(), amp, sim->N, sim->n_fer);
    both("polarization=%s\n", sim->upd_TE && sim->upd_TM ? "both" : (sim->upd_TE ? "TE" : "TM"));   // MODE
    both("omega_res=%.17g\ndt=%.17g\nspp=%" PRId64 "\nn_rec=%" PRId64 "\nn_window=%" PRId64 "\nblew_up=%d\n",
         R.omega, dt_d, R.spp, R.rec_count, R.w_count, (int)R.blew_up);
    both("# средние по окну (последние last_frac записанных периодов)\n");
    both("dTxx_avg=%.10e\nP_avg=%.10e\nP_src_avg=%.10e\nPdiss_avg=%.10e\n", dTxx_avg, P_avg, Psrc_avg, Pdiss_avg);
    both("Pdiss_sigma_e_E2=%.10e\nPdiss_sigma_m_H2=%.10e\nPdiss_H_dMdt=%.10e\nP_num_residual=%.10e\n", Pe_avg, Pm_avg, Pmag_avg, Pnum_avg);
    both("Hn_min_window=%.6e\nHn_max_window=%.6e\n", R.w_Hmin, R.w_Hmax);
    both("# как в ноутбуке (P = P_src/dt -- завышено в 1/dt раз)\n");
    both("force_per_power_code=%.10e\nforce_per_kW=%.10e\nrel_dif=%.10e\n", fpp_code, fpkw, rel_dif);
    both("# исправленная нормировка мощности (P_src = -<j.E>)\n");
    both("force_per_power_code_src=%.10e\nforce_per_kW_src=%.10e\nrel_dif_src=%.10e\nrel_dif_src_plus_num=%.10e\n",
         fpp_code_src, fpkw_src, rel_src, rel_num);
    both("hysteresis_area=%.10e\n", hyst_area);
    if (gap_on) {   // GAP: итоги тождества импульса в зазоре по окну усреднения (README §12.1--12.2, 12.5)
        const long double wn = (long double)R.w_count;
        const long double G_end = sim->gap_momentum(), Gx_end = sim->gap_extra_momentum(tcorr);
        const bool v = gs.win_valid != 0 && R.w_count > 0;
        const long double tau = wn * sim->dt;
        const long double DT = v ? gs.w_DT.s / wn : (long double)NaN;
        const long double Dg = v ? -(G_end - gs.G_win0) / tau : (long double)NaN;
        const long double Rg = DT - Dg, sc = v ? gs.w_sc.s / wn : (long double)NaN;
        const long double DTc = v ? gs.w_DTc.s / wn : (long double)NaN;
        const long double Dgc = v ? -((G_end + Gx_end) - (gs.G_win0 + gs.Gx_win0)) / tau : (long double)NaN;
        const double fkw_c = (std::fabs(Psrc_avg) > 1e-300) ? (double)(1e5L * dTxx_avg / (C_LIGHT * Psrc_avg)) : NaN;
        const double fkw_DT = (std::fabs(Psrc_avg) > 1e-300) ? (double)(1e5L * DT / (C_LIGHT * Psrc_avg)) : NaN;
        both("# GAP: тождество импульса в зазоре; D_T=<T^Y(a)-T^Y(-a)>, D_g=-(G(t_end)-G(t_win))/tau, R=D_T-D_g (README §12)\n");
        both("gap_iL=%d\ngap_iR=%d\ngap_x_left=%.10g\ngap_x_right=%.10g\ngap_exact=%d\ngap_shifted=%d\ntensor_correction=%s\n",
             sim->gap_iL, sim->gap_iR, (double)sim->xA[sim->gap_iL], (double)sim->xA[sim->gap_iR], (int)sim->gap_exact,
             (int)(sim->gap_iL != sim->iL_A || sim->gap_iR != sim->iR_A), cfg.s("tensor_correction").c_str());
        both("D_T_avg=%.10e\nD_g_avg=%.10e\nR_gap_avg=%.10e\nR_over_D_T=%.10e\nR_over_scale=%.10e\nR_rel_max_period=%.10e\n",
             (double)DT, (double)Dg, (double)Rg, (double)(std::fabs(Rg) / std::fabs(DT)), (double)(std::fabs(Rg) / sc),
             (double)gs.Rrel_max);
        both("gap_flux_scale=%.10e\ndTxx_minus_D_T=%.10e\nG_gap_window_start=%.10e\nG_gap_end=%.10e\n",
             (double)sc, (double)(dTxx_avg - DT), (double)(v ? gs.G_win0 : (long double)NaN), (double)G_end);
        both("D_T_corr_avg=%.10e\nD_g_corr_avg=%.10e\nR_corr_avg=%.10e\n", (double)DTc, (double)Dgc, (double)(DTc - Dgc));
        both("# Н/кВт = 1e5*F/(c*P_src), c=2.99792458e10 (не зависит от length_unit_cm, area_cm2; force_per_kW* выше верны лишь при time_unit_s=1/c)\n");
        both("force_per_kW_src_c=%.10e\nD_T_force_per_kW_src_c=%.10e\n", fkw_c, fkw_DT);
        {   // SYNC/FIT: стробоскопический алиасинг 2*omega0 при spp*dt != T (README §13.1)
            const double tau_b = (double)R.spp * dt_d, blkT = tau_b - R.T;
            const double w_al = 2 * R.omega * std::fabs(blkT) / tau_b;
            both("# SYNC: T/dt, spp*dt-T и частота стробоскопического алиасинга 2*omega0 (медленная «мода» G_gap/W_field/D_T)\n");
            both("T_over_dt=%.12f\nblock_minus_T=%.10e\nomega_alias_2w0=%.10e\nT_alias_periods=%.10e\n", R.T / dt_d, blkT, w_al,
                 (w_al > 0) ? 2 * M_PI / w_al / tau_b : std::numeric_limits<double>::infinity());
        }
        printf("[main] GAP: D_T=%.4e D_g=%.4e R=%.3e |R|/|D_T|=%.2e |R|/scale=%.2e; dTxx(старый)-D_T=%.3e; Н/кВт(с c)=%.4e\n",
               (double)DT, (double)Dg, (double)Rg, (double)(std::fabs(Rg) / std::fabs(DT)), (double)(std::fabs(Rg) / sc),
               (double)(dTxx_avg - DT), fkw_c);
    }
    if (pulse_on) {   // PULSE: суммы толчков за цикл (средние по циклам с накачкой)
        const long double nsrc = (long double)gs.src_n;
        auto MM = [&](const KahanL& k) { return gs.src_n > 0 ? (double)(k.s / nsrc) : NaN; };
        const double nskj = (gs.src_n > 0 && std::fabs(gs.src_Esrc.s) > 1e-300L)
                            ? (double)(1e5L * gs.src_imp.s / (C_LIGHT * gs.src_Esrc.s)) : NaN;
        const double nskj_old = (gs.src_n > 0 && std::fabs(gs.src_Esrc.s) > 1e-300L)
                            ? (double)(1e5L * gs.src_imp_old.s / (C_LIGHT * gs.src_Esrc.s)) : NaN;
        both("# PULSE: за цикл: impulse=int(T^Y(a)-T^Y(-a))dt, dG=G(конец)-G(начало), R=impulse+dG; *_old -- по Txx_at (README §12.4)\n");
        both("pulse_cycle_steps=%lld\npulse_cycles_done=%lld\npulse_src_cycles_counted=%lld\n",
             (long long)cyc_steps, (long long)gs.cycles_done, (long long)gs.src_n);
        both("pulse_impulse_mean=%.10e\npulse_impulse_old_mean=%.10e\npulse_dG_mean=%.10e\npulse_R_mean=%.10e\npulse_R_rel_max=%.10e\n",
             MM(gs.src_imp), MM(gs.src_imp_old), MM(gs.src_dG), MM(gs.src_R), (double)gs.Rimp_rel_max);
        both("pulse_impulse_corr_mean=%.10e\npulse_E_src_mean=%.10e\npulse_E_diss_mean=%.10e\n",
             MM(gs.src_impc), MM(gs.src_Esrc), MM(gs.src_Ediss));
        both("pulse_impulse_total_all_cycles=%.10e\npulse_impulse_old_total_all_cycles=%.10e\npulse_dG_total_all_cycles=%.10e\n",
             (double)gs.cum_imp.s, (double)gs.cum_imp_old.s, (double)gs.cum_dG.s);
        both("pulse_N_s_per_kJ=%.10e\npulse_N_s_per_kJ_old=%.10e\n", nskj, nskj_old);
    }
    auto kW = [&](double F) { return (std::fabs(Psrc_avg) > 1e-300) ? (double)(1e5L * F / (C_LIGHT * Psrc_avg)) : NaN; };
    if (uf_on) {   // USERFORCE: средние по окну (last_frac), README §13.4
        const long double wn = (long double)R.w_count;
        const bool v = ufs.win_valid != 0 && R.w_count > 0;
        long double gL = 0, gg = 0, gR = 0;
        sim->uf_pre(gL, gg, gR);                       // импульсы по конечному состоянию (E^{n+1}, H^{n+3/2})
        const long double tau = wn * sim->dt;
        double avg[UF_NACC];
        for (int q = 0; q < UF_NACC; ++q) avg[q] = v ? (double)(ufs.w[q].s / wn) : NaN;
        const double dGb = v ? (double)(((gL + gR) - ufs.Gb_win0) / tau) : NaN;
        const double RM = avg[UF_MS] - avg[UF_DT] + dGb;
        both("# USERFORCE: сила по (32.1*), вариант Б (eps, mu вещественные; j_e = sigma_e E + j_src, j_m = sigma_m H + j_src отдельно), README §13.4\n");
        both("#   F_user = (1/c) j_e x B - s (1/c) j_m x D + (1/c) dP/dt x B - (1/c) dM/dt x D - (E^2 grad eps + H^2 grad mu)/8pi [+ F_jump_vac]\n");
        both("#   F_M (Минковский) = то же без f_dyn и со знаком s=+1; тождество: F_M_sum = D_T_flux - d(G_L+G_R)/dt (R_M -> 0)\n");
        both("user_force_jm_sign=%g\nuser_force_include_jump=%d\nuser_force_jump_tensor=%s\nramp_shape=%s\nperiod_sync=%d\n",
             (double)uf_s, uf_inc, cfg.s("user_force_jump_tensor").c_str(), cfg.s("ramp_shape").c_str(), (int)cfg.i("period_sync"));
        for (int q = 0; q < UF_SC; ++q) both("%s_avg=%.10e\n", UF_NAMES[q], avg[q]);
        both("dGb_dt_window=%.10e\nR_M_window=%.10e\nR_M_rel_max_period=%.10e\n", dGb, RM, (double)ufs.Rrel_max);
        for (int q = 0; q < UF_SC; ++q) both("%s_N_per_kW=%.10e\n", UF_NAMES[q], kW(avg[q]));
        both("hyst_fraction=%.10e\nP_num_over_P_src=%.10e\n", (std::fabs(Psrc_avg) > 1e-300) ? Pmag_avg / Psrc_avg : NaN,
             (std::fabs(Psrc_avg) > 1e-300) ? Pnum_avg / Psrc_avg : NaN);
        printf("[main] USERFORCE: F_user_sum=%.4e (%.3e Н/кВт), F_user_dyn=%.4e, F_user_faces=%.4e, F_M_sum=%.4e, R_M=%.2e, "
               "max|R_M|/scale=%.2e\n", avg[UF_US], kW(avg[UF_US]), avg[UF_DYN], avg[UF_FACES], avg[UF_MS], RM, (double)ufs.Rrel_max);
    }
    if (cfg.i("gap_fit_slow") != 0) {   // FIT: медленная мода и постоянная составляющая (README §13.3)
        std::vector<std::string> head; std::vector<std::vector<double>> cols;
        const int nharm = (int)cfg.i("gap_fit_nharm"), nboot = (int)cfg.i("gap_fit_boot");
        const double tau_b = (double)R.spp * dt_d;
        const double w_al = 2 * R.omega * std::fabs(tau_b - R.T) / tau_b;
        both("# FIT: G(t) = a + b t + sum_j (A_j cos w_j t + B_j sin w_j t) по periods.csv; D_const = -b; для F_*: int F dt = a + F_const t + ...\n");
        both("#   ошибка: max(AR(1): МНК*sqrt((1+rho)/(1-rho)), блочный бутстрэп остатков, систематика окна _sys); omega_alias_2w0 = 2 omega0 |spp dt - T|/(spp dt)\n");
        if (!read_periods_csv(per_path, head, cols)) {
            both("fit_ok=0\n");
        } else {
            auto col = [&](const char* nm) -> int { for (size_t j = 0; j < head.size(); ++j) if (head[j] == nm) return (int)j; return -1; };
            const int it = col("t_end"), ig = col("G_gap");
            std::vector<double> w_slow;
            if (it >= 0 && ig >= 0) {
                std::vector<long double> tt, yy;
                for (size_t k = 0; k < cols[it].size(); ++k)
                    if (std::isfinite(cols[it][k]) && std::isfinite(cols[ig][k])) { tt.push_back(cols[it][k]); yy.push_back(cols[ig][k]); }
                const SlowFit F = slow_fit(tt, yy, nharm, std::vector<double>(), tau_b, nboot);
                both("fit_ok=%d\nfit_rows=%d\nfit_t_span=%.10e\n", (int)F.ok, F.n, F.t_span);
                if (F.ok) {
                    w_slow = F.w;
                    for (size_t j = 0; j < F.w.size(); ++j) {
                        const std::string sfx = (j == 0) ? "" : ("_" + std::to_string(j + 1));
                        both("omega_slow%s=%.10e\nT_slow%s=%.10e\nT_slow_periods%s=%.10e\nA_slow%s=%.10e\n", sfx.c_str(), F.w[j],
                             sfx.c_str(), 2 * M_PI / F.w[j], sfx.c_str(), 2 * M_PI / F.w[j] / tau_b, sfx.c_str(), F.amp[j]);
                    }
                    const int is_alias = (!F.w.empty() && w_al > 0 && std::fabs(F.w[0] / w_al - 1) < 1e-3) ? 1 : 0;
                    both("omega_alias_2w0=%.10e\nslow_is_alias_2w0=%d\n", w_al, is_alias);
                    both("D_const=%.10e\nD_const_err=%.10e\nD_const_err_ols=%.10e\nD_const_err_ar1=%.10e\nD_const_err_boot=%.10e\n"
                         "D_const_err_sys=%.10e\n", -F.b, F.err(), F.se_ols, F.se_ar1, F.se_boot, F.se_sys);
                    both("fit_resid_rms=%.10e\nfit_resid_max=%.10e\nfit_rho1=%.6f\nfit_acf_lag=%d\nfit_boot_block=%d\nfit_boot_n=%d\n",
                         F.rms, F.maxres, F.rho, F.acf_lag, F.boot_L, F.n_boot);
                    both("D_const_N_per_kW=%.10e\nD_const_err_N_per_kW=%.10e\n", kW(-F.b), kW(F.err()));
                    printf("[main] FIT: omega_slow=%.6e (алиас 2w0: %.6e, %s), T_slow=%.4g периодов, A_slow=%.4e; D_const=%.4e +- %.2e "
                           "(%.3e +- %.2e Н/кВт)\n", F.w.empty() ? NaN : F.w[0], w_al, is_alias ? "совпадает" : "НЕ совпадает",
                           F.w.empty() ? NaN : 2 * M_PI / F.w[0] / tau_b, F.amp.empty() ? NaN : F.amp[0], -F.b, F.err(),
                           kW(-F.b), kW(F.err()));
                }
            } else {
                both("fit_ok=0\n# FIT: нет столбца G_gap (gap_diag=0) -> D_const не определён; частота ищется по int F_user_sum dt\n");
            }
            static const char* FCOLS[] = {"F_user_sum", "F_user_left", "F_user_ferrite", "F_user_right", "F_user_faces",
                                          "F_user_dyn", "F_jump_vac", "F_M_sum", "D_T"};
            for (const char* nm : FCOLS) {
                const int jf = col(nm);
                if (it < 0 || jf < 0) continue;
                std::vector<long double> tt, yy;
                long double I = 0, tprev = NaN;
                for (size_t k = 0; k < cols[it].size(); ++k) {
                    const double tk = cols[it][k], Fk = cols[jf][k];
                    if (!std::isfinite(tk) || !std::isfinite(Fk)) continue;
                    // шаг интеграла = tau (длина периода записи); фактическая разность t -- только при пропуске строк
                    const long double dtk = std::isfinite((double)tprev) ? (long double)tk - tprev : (long double)tau_b;
                    I += (long double)Fk * ((std::fabs((double)(dtk - tau_b)) < 0.5 * tau_b) ? (long double)tau_b : dtk);
                    tprev = tk;
                    tt.push_back(tk); yy.push_back(I);
                }
                const SlowFit F = slow_fit(tt, yy, w_slow.empty() ? nharm : 0, w_slow, tau_b, nboot);
                if (w_slow.empty() && F.ok) w_slow = F.w;
                both("%s_const=%.10e\n%s_const_err=%.10e\n%s_const_N_per_kW=%.10e\n%s_const_err_N_per_kW=%.10e\n",
                     nm, F.ok ? F.b : NaN, nm, F.ok ? F.err() : NaN, nm, F.ok ? kW(F.b) : NaN, nm, F.ok ? kW(F.err()) : NaN);
                if (!std::strcmp(nm, "F_user_sum") && F.ok)
                    printf("[main] FIT: F_user_sum_const=%.4e +- %.2e (%.3e +- %.2e Н/кВт)\n", F.b, F.err(), kW(F.b), kW(F.err()));
            }
        }
    }
    both("wall_time_s=%.1f\npeak_rss_mb=%.1f\n", total_wall, peak_rss_mb());
    if (fsum) fclose(fsum);
    printf("[main] FORCE/POWER: %.4e (код.ед.), %.4e Н/кВт   [с P_src: %.4e, %.4e Н/кВт]\n", fpp_code, fpkw, fpp_code_src, fpkw_src);
    printf("[main] check_energy_balance: P_avg = %.4e, Pdiss_avg=%.4e rel_dif=%.6g\n", P_avg, Pdiss_avg, rel_dif);
    printf("[main] баланс с P_src: P_src=%.4e, P_num=%.4e, Pdiss=%.4e -> rel(P_src,Pdiss)=%.3g, rel(P_src+P_num,Pdiss)=%.3g\n",
           Psrc_avg, Pnum_avg, Pdiss_avg, rel_src, rel_num);
    printf("[main] Итого: %s, пик памяти %.0f МБ, результаты в %s\n", fmt_dur(total_wall).c_str(), peak_rss_mb(), out_dir.string().c_str());
    return 0;
}

int main(int argc, char** argv) {
    try {
        return real_main(argc, argv);
    } catch (const std::bad_alloc&) {
        fprintf(stderr, "ОШИБКА: не хватает памяти (std::bad_alloc). Уменьшите n_grid/N или используйте pr2d_algo=rows.\n");
        return 3;
    } catch (const std::exception& e) {
        fprintf(stderr, "ОШИБКА: %s\n", e.what());
        return 2;
    }
}
