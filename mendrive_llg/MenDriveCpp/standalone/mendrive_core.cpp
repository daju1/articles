// mendrive_core.cpp  (автономная версия: MenDriveCpp/standalone/)
//
// Копия ../mendrive_core.cpp (C++ порт резонатора МенДрайв: JA / LLG / Hybrid /
// Preisach / Preisach2D, СГС) с МИНИМАЛЬНЫМИ исправлениями. Численная схема и
// физика не изменены. Все отличия от оригинала помечены:
//   // FIX:  -- исправление ошибки (память, индексация, переполнение, UB);
//   // PERF: -- оптимизация БЕЗ изменения арифметики (те же значения);
//   // DIAG: -- новая диагностика (на динамику не влияет);
//   // NOTE: -- замечание к оригинальному коду, оставленному без изменений;
//   // MODE: -- выбор поляризации (TE/TM) и расширенный набор режимов возбуждения
//                (соответствие driving_mode ноутбуков MenDrive_qnm*.ipynb), феррит 'Linear',
//                eps/mu стенок, фаза источника. При параметрах по умолчанию старые режимы
//                считают ТЕ ЖЕ числа (бит-в-бит), что исходное ядро.
//   // GAP:  -- диагностика тождества импульса в вакуумном зазоре (точное дискретное
//                тождество схемы Йи, хук поправки тензора extra_stress_xx); на динамику не влияет;
//   // WAVE: -- форма сигнала источника (src_waveform = sine | saw | saw_rev | square_asym | harm2);
//   // PULSE:-- режим накачка -> затухание (src_on_periods, src_off_periods, src_cycles).
//                При src_waveform=sine, src_time_reverse=0, src_cycles=0 (по умолчанию) источник
//                считается прежней формулой amp*ramp*sin(w t) -- бит-в-бит.
//   // RAMP: -- форма разгона (ramp_shape: linear | cos2); по умолчанию linear -- бит-в-бит;
//   // SYNC: -- явный шаг по времени dt_override (period_sync=1: целое число шагов на период, README §13.1);
//   // USERFORCE: -- сила по формуле пользователя (32.1*), вариант Б, и точный дискретный баланс Минковского
//                по областям (uf_pre/uf_post, README §13.4); на динамику не влияет.
//   // FIX-HC: -- проверка гистерезиса 2026-11-29 (REPORT_hysteresis_check_2026-11-29.md, README §14):
//                энергосогласованный неявный шаг Preisach (preisach_solver=exact: частичное переключение реле
//                на пороге, невязка F_res = 0) и защита от деления на 0 в секущей dM/dH. По умолчанию
//                (preisach_solver=cpp) арифметика прежняя бит-в-бит.
//   // FIX-HC2: -- то же для Preisach2D (rows и bits; README §14.5): preisach_solver=exact -- точный корень
//                неявного уравнения по лестнице порогов alpha_ij/beta_ij с частичным переключением реле
//                (одна дробная доля fr_i на строку сетки, память O(n_grid) на ячейку); защита от 0/0 в секущей
//                (только там, где прежний код давал NaN). По умолчанию (cpp) арифметика прежняя бит-в-бит.
//
// Этот файл можно:
//   (а) включить в main.cpp (#include "mendrive_core.cpp") -- автономная программа;
//   (б) собрать как разделяемую библиотеку для старой ctypes-обёртки
//       (extern "C" API ниже совместим с mendrive_ctypes.py без изменений).
//
// Соответствие Python-реализации:
//   langevin_L        -> langevin_L()
//   JASmoothRK4Robust -> struct JAEngine   (численная dM/dH -- без сингулярности при H->0)
//   LLGVector         -> struct LLGEngine  (Rodrigues-rotation + демпфирование Гильберта)
//   LLGJAHybrid       -> связка внутри MenDriveSim::step_once (ferrite_model==2)
//   MenDriveFDTD      -> struct MenDriveSim

#include <vector>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <algorithm>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <atomic>
#include <functional>
#ifdef USE_OPENMP
#include <omp.h>
#endif

enum {
    JA         = 0,
    LLG        = 1,
    Hybrid     = 2,
    Preisach   = 3,
    Preisach2D = 4,
    Linear     = 5,   // MODE: линейный феррит B = mu*H (mu_yy_lin, mu_zz_lin), sigma_m = sigma_m_leak;
                      //       эталон для сверки с линейными моделями MenDrive_qnm*.ipynb
} FERRITE_CODE;

// ----------------------------------------------------------------------------
// MODE: режимы возбуждения и поляризации.
//
// 1D-модель: поля зависят только от x (k_y = k_z = 0), поэтому уравнения Максвелла
// распадаются на ДВЕ независимые пары (в линейной среде без гиротропии):
//   TE = (Ey, Hz):  dEy/dt = -dHz/dx - 4 pi je_y,   dBz/dt = -dEy/dx - 4 pi jm_z
//   TM = (Ez, Hy):  dEz/dt = +dHy/dx - 4 pi je_z,   dBy/dt = +dEz/dx - 4 pi jm_y
// (c = 1; Гауссова система; rot H = dD/dt + 4 pi j_e, rot E = -dB/dt - 4 pi j_m --
// как в ячейке 74 ноутбуков). Названия TE/TM -- как в ноутбуках MenDrive_qnm*: TE означает
// Hz != 0, Ez = 0 (is_TE), TM -- Ez != 0, Hz = 0 (is_TM).
//   je_y, jm_z -> TE;   je_z, jm_y -> TM.
// Коды 0 и 1 -- прежние 'magnetic_right' и 'electric_left' (значения не менялись).
// NOTE: прежний комментарий «1 = electric_left - MenDrive_qnm-mode2_je_z_TM.ipynb» был
//       неточен: код 1 всегда возбуждал je_y -> Ey (TE, = driving_mode_1 ноутбука
//       MenDrive_qnm.ipynb), а не je_z (TM, mode2). Для je_z теперь есть EXC_JE_Z_LEFT.
// ----------------------------------------------------------------------------
enum {
    EXC_JM_Z_RIGHT = 0,  // 'magnetic_right' / 'jm_z_right': TE, driving_mode_3/_4 ('jm_z, TE'), mode3-ноутбук
    EXC_JE_Y_LEFT  = 1,  // 'electric_left'  / 'je_y_left' : TE, driving_mode_1 ('je_y, k_y=0, TE'), MenDrive_qnm.ipynb
    EXC_JE_Z_LEFT  = 2,  // 'je_z_left'  : TM, driving_mode_0/_2 ('je_z, TM'), mode2-ноутбук
    EXC_JM_Y_RIGHT = 3,  // 'jm_y_right' : TM, driving_mode_5 ('jm_y, k_y=0, TM')
    EXC_JE_Y_RIGHT = 4,  // 'je_y_right' : TE (в ноутбуках нет)
    EXC_JE_Z_RIGHT = 5,  // 'je_z_right' : TM (в ноутбуках нет)
    EXC_JM_Z_LEFT  = 6,  // 'jm_z_left'  : TE (в ноутбуках нет)
    EXC_JM_Y_LEFT  = 7,  // 'jm_y_left'  : TM (в ноутбуках нет)
    EXC_COUNT      = 8
};
enum { POL_AUTO = 0, POL_TE = 1, POL_TM = 2, POL_BOTH = 3 };

static inline bool exc_is_magnetic(int e) { return e == EXC_JM_Z_RIGHT || e == EXC_JM_Y_RIGHT || e == EXC_JM_Z_LEFT || e == EXC_JM_Y_LEFT; }
static inline bool exc_is_z(int e)        { return e == EXC_JM_Z_RIGHT || e == EXC_JE_Z_LEFT || e == EXC_JE_Z_RIGHT || e == EXC_JM_Z_LEFT; }
static inline bool exc_is_right(int e)    { return e == EXC_JM_Z_RIGHT || e == EXC_JM_Y_RIGHT || e == EXC_JE_Y_RIGHT || e == EXC_JE_Z_RIGHT; }
// je_y, jm_z -> TE; je_z, jm_y -> TM
static inline int exc_polarization(int e) { return (exc_is_magnetic(e) == exc_is_z(e)) ? POL_TE : POL_TM; }

// WAVE: формы сигнала источника и нормировка (README §12.3).
enum { WF_SINE = 0, WF_SAW = 1, WF_SAW_REV = 2, WF_SQUARE_ASYM = 3, WF_HARM2 = 4 };
enum { NORM_RMS = 0, NORM_PEAK = 1 };
// GAP: выбор поправки тензора в диагностике зазора (README §12.6).
enum { TC_NONE = 0, TC_USER = 1 };

// MODE: дополнительные параметры (по умолчанию -- поведение исходного ядра).
struct ModeOptions {
    int polarization = POL_BOTH;      // POL_BOTH = как в исходном ядре (обновляются все 4 компоненты)
    long double src_k_phase = 0.0;    // Re K источника: j = amp*ramp*exp(-xi/delta)*sin(w t - k xi)
    int src_sigma_fix = 0;            // 1: источник je делится на (eps + 2 pi sigma dt) (согласованная полунеявная схема)
    long double eps_left = 1.0, eps_ferrite = 1.0;   // диэлектрическая проницаемость стенок
    long double mu_yy_lin = 1.0;      // mu для Hy в феррите (JA/Preisach/Preisach2D/Linear; в LLG/Hybrid Hy через dMy/dt)
    long double mu_zz_lin = 1.0;      // mu для Hz в феррите (только Linear)
    // WAVE: форма сигнала j(t) = amp*ramp*w(w0 t); по умолчанию w = sin (прежняя формула бит-в-бит)
    int src_waveform = WF_SINE;       // WF_SINE | WF_SAW | WF_SAW_REV | WF_SQUARE_ASYM | WF_HARM2
    int src_norm = NORM_RMS;          // NORM_RMS: rms(w) = 1/sqrt(2) (как у sin); NORM_PEAK: max|w| = 1
    long double src_edge = 0.05;      // ширина сглаживания фронтов (доля периода), 0 = разрыв
    long double src_duty = 0.5;       // square_asym: доля периода с положительным уровнем
    int src_time_reverse = 0;         // 1: w(phi) -> w(-phi) (обращение времени формы)
    long double src_h2 = 0.5;         // harm2: w = sin(phi) + h2*sin(2 phi + h2_phase)
    long double src_h2_phase = 0.78539816339744830962L;
    // PULSE: циклы «накачка src_on_periods периодов -> пауза src_off_periods», всего src_cycles
    long double src_on_periods = 0.0, src_off_periods = 0.0;
    long double src_pulse_edge = 1.0; // длительность гладкого фронта огибающей, периодов
    int src_cycles = 0;               // 0 = режим выключен (огибающая = прежний ramp)
    // RAMP/SYNC (README §13.2): по умолчанию -- прежнее поведение бит-в-бит
    int ramp_shape = 0;               // 0: линейный разгон t/(ramp_periods T); 1: cos^2-разгон S(x) = (1 - cos(pi x))/2
    long double dt_override = 0.0;    // > 0: шаг по времени задан явно (period_sync=1: dt = T/spp, T/dt -- целое)
    // FIX-HC: решатель неявного шага Preisach (1D): 0 = прежний (демпф. секущая, n_newton итераций, реле целиком);
    //         1 = exact (точный корень монотонной F(H), частичное переключение реле на пороге, README §14)
    //         FIX-HC2: действует и на Preisach2D (rows и bits, README §14.5)
    int preisach_solver = 0;
};

// FIX: алгоритм хранения состояния Preisach2D.
//   PR2D_BITS -- бит-упакованное состояние (1 бит на пару вместо int8, память /8),
//                суммирование M в ТОМ ЖЕ порядке, что в оригинале -> те же числа;
//   PR2D_ROWS -- точное «строчное» представление: для каждой строки hc_i сетки
//                состояние реле вдоль hi_j всегда имеет вид (+1..+1,-1..-1)
//                (alpha_ij и beta_ij монотонны по j), т.е. задаётся одним целым
//                K_i. Память O(n_grid) на ячейку вместо O(n_grid^2), время шага
//                O(n_grid) вместо O(n_grid^2). Состояния реле совпадают точно;
//                M отличается от PR2D_BITS только округлением суммы (~1e-15).
enum { PR2D_BITS = 0, PR2D_ROWS = 1 };

static inline long double langevin_L(long double x) {
    if (std::fabs(x) < 1e-6) { return x/3.0 - x*x*x/45.0; }
    return 1.0/std::tanh(x) - 1.0/x;
}

// ----------------------------------------------------------------------------
// PERF: минимальный пул потоков на std::thread (без внешних зависимостей; Apple
// clang не умеет -fopenmp без brew libomp). Используется для параллельного
// обхода ячеек феррита. Каждая ячейка пишет только свои данные, суммы
// собираются ПОСЛЕДОВАТЕЛЬНО в фиксированном порядке -> результат не зависит
// от числа потоков (детерминирован, бит-в-бит как при 1 потоке).
// ----------------------------------------------------------------------------
class ParallelPool {
public:
    explicit ParallelPool(int n_threads) : n_(std::max(1, n_threads)) {
        for (int t = 1; t < n_; ++t) workers_.emplace_back([this] { worker_loop(); });
    }
    ~ParallelPool() {
        { std::lock_guard<std::mutex> lk(m_); stop_ = true; ++gen_; }
        cv_.notify_all();
        for (auto& w : workers_) w.join();
    }
    ParallelPool(const ParallelPool&) = delete;
    ParallelPool& operator=(const ParallelPool&) = delete;
    int size() const { return n_; }

    void parallel_for(int n_items, const std::function<void(int)>& fn) {
        if (n_ <= 1 || n_items <= 1) { for (int i = 0; i < n_items; ++i) fn(i); return; }
        {
            std::lock_guard<std::mutex> lk(m_);
            job_ = &fn; n_items_ = n_items; next_.store(0);
            active_ = (int)workers_.size(); ++gen_;
        }
        cv_.notify_all();
        run_items(fn);
        std::unique_lock<std::mutex> lk(m_);
        cv_done_.wait(lk, [this] { return active_ == 0; });
        job_ = nullptr;
    }
private:
    void run_items(const std::function<void(int)>& fn) {
        for (;;) { int i = next_.fetch_add(1); if (i >= n_items_) break; fn(i); }
    }
    void worker_loop() {
        long long seen = 0;
        for (;;) {
            const std::function<void(int)>* job = nullptr;
            {
                std::unique_lock<std::mutex> lk(m_);
                cv_.wait(lk, [&] { return gen_ != seen; });
                seen = gen_;
                if (stop_) return;
                job = job_;
            }
            run_items(*job);
            {
                std::lock_guard<std::mutex> lk(m_);
                if (--active_ == 0) cv_done_.notify_one();
            }
        }
    }
    int n_;
    std::vector<std::thread> workers_;
    std::mutex m_;
    std::condition_variable cv_, cv_done_;
    const std::function<void(int)>* job_ = nullptr;
    int n_items_ = 0;
    std::atomic<int> next_{0};
    int active_ = 0;
    long long gen_ = 0;
    bool stop_ = false;
};

struct JAEngine {
    long double Ms, a, alpha, k, c, sigma_m_leak, H0_bias;
    int n_sub, n_fp;
    JAEngine(long double Ms_, long double a_, long double alpha_, long double k_, long double c_,
             long double sml, long double H0b, int ns, int nf)
        : Ms(Ms_), a(a_), alpha(alpha_), k(k_), c(c_),
          sigma_m_leak(sml), H0_bias(H0b), n_sub(ns), n_fp(nf) {}

    inline void M_of_Mirr(long double M_irr, long double H, long double M_guess,
                           long double& M_out, long double& Man_out) const {
        long double M = M_guess;
        for (int i = 0; i < n_fp; ++i) {
            long double He = (H + H0_bias) + alpha * M;
            long double Man = Ms * langevin_L(He / a);
            M = (1.0 - c) * M_irr + c * Man;
        }
        long double He = (H + H0_bias) + alpha * M;
        long double Man = Ms * langevin_L(He / a);
        M_out = M; Man_out = Man;
    }

    inline void rhs(long double M_irr, long double H, long double delta, long double M_guess,
                     long double& drhs, long double& M_out) const {
        long double M, Man;
        M_of_Mirr(M_irr, H, M_guess, M, Man);
        long double denom = k * delta - alpha * (Man - M_irr);
        long double denom_safe = (std::fabs(denom) < 1e-9)
                             ? 1e-9 * (denom >= 0 ? 1.0 : -1.0) : denom;
        drhs = (Man - M_irr) / denom_safe;
        M_out = M;
    }

    void integrate_rk4(long double M_irr_old, long double H_old, long double H_new,
                        long double M_guess_old, long double delta,
                        long double& M_irr_out, long double& M_out) const {
        long double h = (H_new - H_old) / n_sub;
        long double M_irr = M_irr_old, M_guess = M_guess_old, H_cur = H_old;
        for (int s = 0; s < n_sub; ++s) {
            long double k1, M1; rhs(M_irr, H_cur, delta, M_guess, k1, M1);
            long double k2, M2; rhs(M_irr + 0.5*h*k1, H_cur + 0.5*h, delta, M1, k2, M2);
            long double k3, M3; rhs(M_irr + 0.5*h*k2, H_cur + 0.5*h, delta, M2, k3, M3);
            long double k4, M4; rhs(M_irr + h*k3, H_cur + h, delta, M3, k4, M4);
            M_irr = M_irr + (h/6.0)*(k1 + 2*k2 + 2*k3 + k4);
            M_irr = std::max(-Ms, std::min(Ms, M_irr));
            H_cur += h; M_guess = M4;
        }
        long double M_final, Man_final;
        M_of_Mirr(M_irr, H_new, M_guess, M_final, Man_final);
        M_irr_out = M_irr;
        M_out = std::max(-Ms, std::min(Ms, M_final));
    }

    // Производная dM/dH считается ЧИСЛЕННО (конечная разность), а не по
    // аналитической формуле -- избегаем сингулярности 1/Heff^2 при Heff->0,
    // которая присутствует в наивной прямой реализации.
    void dM_dH(long double M_irr_old, long double H_old, long double H_new,
               long double M_guess_old, long double delta,
               long double& dMdH_out, long double& M0_out) const {
        long double eps = 1e-6 * std::max((long double)1.0, std::fabs(H_new));
        long double tmp1, M0; integrate_rk4(M_irr_old, H_old, H_new, M_guess_old, delta, tmp1, M0);
        long double tmp2, M1; integrate_rk4(M_irr_old, H_old, H_new + eps, M_guess_old, delta, tmp2, M1);
        dMdH_out = (M1 - M0) / eps; M0_out = M0;
    }

    void newton_branch(long double M_irr_old, long double H_old, long double M_old, long double rhs_extra,
                        long double dt, long double delta, int n_newton, long double max_step,
                        long double& H_new_out, long double& F_out) const {
        long double H_new = H_old - rhs_extra;
        long double leak_coef = 4*M_PI*sigma_m_leak*dt;
        long double dMdH, Mc;
        for (int it = 0; it < n_newton; ++it) {
            dM_dH(M_irr_old, H_old, H_new, M_old, delta, dMdH, Mc);
            long double F = H_new - H_old + 4*M_PI*(Mc - M_old) + leak_coef*H_new + rhs_extra;
            long double Fp = 1.0 + 4*M_PI*dMdH + leak_coef;
            long double Fp_safe = (std::fabs(Fp) < 0.5) ? 0.5*(Fp >= 0 ? 1.0 : -1.0) : Fp;
            long double step = std::max(-max_step, std::min(max_step, F/Fp_safe));
            H_new -= step;
        }
        dM_dH(M_irr_old, H_old, H_new, M_old, delta, dMdH, Mc);
        F_out = H_new - H_old + 4*M_PI*(Mc - M_old) + leak_coef*H_new + rhs_extra;
        H_new_out = H_new;
    }

    // Двусторонняя проверка знака delta=sign(dH/dt), фиксируется единожды по
    // знаку внешнего толчка -- избегает паразитного цикла период-2.
    void implicit_step(long double M_irr_old, long double H_old, long double M_old, long double rhs_extra,
                        long double dt, int n_newton, long double max_step_factor, long double tol,
                        long double& H_new_out, long double& M_irr_out, long double& M_out) const {
        long double max_step = max_step_factor * a;
        long double delta_pred = (-rhs_extra >= 0) ? 1.0 : -1.0;
        long double H_a, F_a;
        newton_branch(M_irr_old, H_old, M_old, rhs_extra, dt, delta_pred, n_newton, max_step, H_a, F_a);
        long double H_new = H_a, delta_final = delta_pred;
        if (std::fabs(F_a) > tol) {
            long double delta_alt = -delta_pred;
            long double H_b, F_b;
            newton_branch(M_irr_old, H_old, M_old, rhs_extra, dt, delta_alt, n_newton, max_step, H_b, F_b);
            if (std::fabs(F_b) < std::fabs(F_a)) { H_new = H_b; delta_final = delta_alt; }
        }
        long double M_irr_f, M_f;
        integrate_rk4(M_irr_old, H_old, H_new, M_old, delta_final, M_irr_f, M_f);
        H_new_out = H_new; M_irr_out = M_irr_f; M_out = M_f;
    }
};

struct Vec3 { long double x, y, z; };

struct LLGEngine {
    long double Ms, gamma, alpha, H0_bias;
    int bias_axis; // 0='none', 1='x', 2='y', 3='z'
    LLGEngine(long double Ms_, long double gamma_, long double alpha_, long double H0_bias_, int bias_axis_)
        : Ms(Ms_), gamma(gamma_), alpha(alpha_), H0_bias(H0_bias_), bias_axis(bias_axis_) {}

    inline Vec3 build_Heff(long double Hy_rf, long double Hz_rf) const {
        Vec3 H{0,0,0};
        if (bias_axis == 1) { H.x = H0_bias; H.y = Hy_rf; H.z = Hz_rf; }
        else if (bias_axis == 2) { H.y = H0_bias + Hy_rf; H.z = Hz_rf; }
        else if (bias_axis == 3) { H.y = Hy_rf; H.z = H0_bias + Hz_rf; }
        else { H.y = Hy_rf; H.z = Hz_rf; }
        return H;
    }
    inline Vec3 initial_M() const {
        Vec3 M{0,0,0};
        if (bias_axis == 1) M.x = Ms; else if (bias_axis == 2) M.y = Ms; else M.z = Ms;
        return M;
    }
    static inline Vec3 cross(const Vec3&a, const Vec3&b) {
        return Vec3{a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
    }
    static inline long double dot(const Vec3&a, const Vec3&b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
    static inline long double norm(const Vec3&a) { return std::sqrt(dot(a,a)); }

    Vec3 rodrigues_rotate(const Vec3& M, const Vec3& Heff, long double dt) const {
        long double Hn = norm(Heff);
        if (Hn <= 1e-300) return M;
        Vec3 axis{Heff.x/Hn, Heff.y/Hn, Heff.z/Hn};
        long double theta = gamma * Hn * dt;
        long double ct = std::cos(theta), st = std::sin(theta);
        long double d = dot(axis, M);
        Vec3 crs = cross(axis, M);
        return Vec3{ M.x*ct + crs.x*st + axis.x*d*(1-ct),
                     M.y*ct + crs.y*st + axis.y*d*(1-ct),
                     M.z*ct + crs.z*st + axis.z*d*(1-ct) };
    }
    Vec3 llg_step_core(const Vec3& M, const Vec3& Heff, long double dt) const {
        Vec3 M1 = rodrigues_rotate(M, Heff, dt);
        Vec3 cross1 = cross(M1, Heff);
        Vec3 damp = cross(M1, cross1);
        Vec3 M2{ M1.x - dt*(gamma*alpha/Ms)*damp.x,
                 M1.y - dt*(gamma*alpha/Ms)*damp.y,
                 M1.z - dt*(gamma*alpha/Ms)*damp.z };
        long double n2 = norm(M2);
        long double n2s = (n2 > 1e-300) ? n2 : 1.0;
        return Vec3{ M2.x*(Ms/n2s), M2.y*(Ms/n2s), M2.z*(Ms/n2s) };
    }
    void step(const Vec3& M, long double Hy_rf, long double Hz_rf, long double dt,
              Vec3& M_new_out, long double& dMy_dt_out, long double& dMz_dt_out) const {
        Vec3 Heff = build_Heff(Hy_rf, Hz_rf);
        Vec3 M_new = llg_step_core(M, Heff, dt);
        dMy_dt_out = (M_new.y - M.y) / dt;
        dMz_dt_out = (M_new.z - M.z) / dt;
        M_new_out = M_new;
    }
};

// Классическая скалярная модель Прейзаха: ансамбль элементарных реле
// (гистеронов) gamma_{alpha,beta}[H], пороги включения/выключения alpha_k>=beta_k
// заданы через физически интерпретируемые Hc=(alpha-beta)/2 (коэрцитивность)
// и Hb=(alpha+beta)/2 (поле взаимодействия/смещения гистерона).
// NOTE: std::normal_distribution зависит от реализации стандартной библиотеки
// (libstdc++ в Linux g++ и libc++ в macOS clang дают РАЗНЫЕ выборки при том же
// seed) -> результаты Preisach (1D) на разных платформах статистически
// эквивалентны, но не совпадают бит-в-бит. Preisach2D от этого свободен.
struct PreisachEngine {
    long double Ms, Hc_mean, Hc_sigma, Hb_sigma;
    int n_hyst;
    std::vector<long double> alpha_k, beta_k, weight_k;

    PreisachEngine(long double Ms_, long double Hc_mean_, long double Hc_sigma_,
                   long double Hb_sigma_, int n_hyst_)
        : Ms(Ms_), Hc_mean(Hc_mean_), Hc_sigma(Hc_sigma_), Hb_sigma(Hb_sigma_), n_hyst(n_hyst_)
    {
        // FIX: защита от n_hyst<=0 и sigma<=0 (UB в std::normal_distribution).
        if (n_hyst < 1) throw std::invalid_argument("Preisach: n_hyst_pr должно быть >= 1");
        if (!(Hc_sigma > 0) || !(Hb_sigma > 0))
            throw std::invalid_argument("Preisach: Hc_sigma_pr и Hb_sigma_pr должны быть > 0");
        alpha_k.resize(n_hyst); beta_k.resize(n_hyst); weight_k.resize(n_hyst);
        std::mt19937 rng(12345); // детерминированный посев -- воспроизводимость сканов
        std::normal_distribution<double> distHc(static_cast<double>(Hc_mean), static_cast<double>(Hc_sigma));
        std::normal_distribution<double> distHb(0.0, static_cast<double>(Hb_sigma));
        long double wsum = 0.0;
        for (int k = 0; k < n_hyst; ++k) {
            long double Hc = std::fabs((long double)distHc(rng));
            long double Hb = (long double)distHb(rng);
            alpha_k[k] = Hb + Hc;
            beta_k[k] = Hb - Hc;
            weight_k[k] = 1.0;
            wsum += 1.0;
        }
        for (auto& w : weight_k) w *= (Ms / wsum);
        // FIX-HC: порядки реле по alpha (возр.) и beta (убыв.) -- только для preisach_solver=exact
        ordA.resize(n_hyst); ordB.resize(n_hyst);
        for (int k = 0; k < n_hyst; ++k) { ordA[k] = k; ordB[k] = k; }
        std::stable_sort(ordA.begin(), ordA.end(), [&](int x, int y) { return alpha_k[x] < alpha_k[y]; });
        std::stable_sort(ordB.begin(), ordB.end(), [&](int x, int y) { return beta_k[x] > beta_k[y]; });
        alA.resize(n_hyst); beB.resize(n_hyst);
        for (int p = 0; p < n_hyst; ++p) { alA[p] = alpha_k[ordA[p]]; beB[p] = beta_k[ordB[p]]; }
    }
    std::vector<int> ordA, ordB;          // FIX-HC
    std::vector<long double> alA, beB;    // FIX-HC: alpha по возрастанию, beta по убыванию

    // Квазистатическое (rate-independent) переключение реле по направлению
    // движения поля H_old->H_new; state[k] -- текущий выход гистерона (+-1).
    void step(int8_t* state, long double H_old, long double H_new,
              long double& M_out) const {
        bool rising = H_new >= H_old;
        for (int k = 0; k < n_hyst; ++k) {
            if (rising) { if (H_new >= alpha_k[k]) state[k] = 1; }
            else { if (H_new <= beta_k[k]) state[k] = -1; }
        }
        long double M = 0.0;
        for (int k = 0; k < n_hyst; ++k) M += weight_k[k] * state[k];
        M_out = M;
    }

    // PERF: пробное вычисление M без копирования вектора состояния (в оригинале
    // на каждой итерации делалась копия std::vector<int8_t> trial = state --
    // лишняя аллокация n_hyst байт). Арифметика и порядок суммирования те же.
    long double trial_M(const int8_t* state, long double H_old, long double H_new) const {
        bool rising = H_new >= H_old;
        long double M = 0.0;
        for (int k = 0; k < n_hyst; ++k) {
            int8_t s = state[k];
            if (rising) { if (H_new >= alpha_k[k]) s = 1; }
            else { if (H_new <= beta_k[k]) s = -1; }
            M += weight_k[k] * s;
        }
        return M;
    }

    // Неявная состыковка с уравнением ротора H по аналогии с
    // JAEngine::newton_branch, но без аналитической dM/dH -- ансамбль реле
    // rate-independent, поэтому используем демпфированную квазиньютоновскую
    // итерацию с консервативным знаменателем (1 + leak_coef).
    void implicit_step(int8_t* state, long double H_old, long double M_old,
                        long double rhs_extra, long double leak_coef, int n_iter,
                        long double& H_new_out, long double& M_new_out) const {
        long double H_new = H_old - rhs_extra;
        long double M_new = M_old;
        const long double tol = 1e-10;
        for (int it = 0; it < n_iter; ++it) {
            M_new = trial_M(state, H_old, H_new);   // PERF: вместо копии trial
            long double F = H_new - H_old + 4*M_PI*(M_new - M_old) + leak_coef*H_new + rhs_extra;
            // FIX-HC: при H_new - H_old == -1e-15 знаменатель секущей = 0 -> inf/NaN и blow-up; в остальных случаях -- как было
            const long double dH_sec = H_new - H_old + 1e-15;
            long double dM_dH = (dH_sec != 0) ? (M_new - M_old) / dH_sec : 0.0L;
            long double denom = 1.0 + 4*M_PI*dM_dH + leak_coef;
            long double damping = 0.5;  // коэффициент демпфирования
            long double delta = F / denom;
            H_new -= damping * delta;

            if (std::abs(delta) < tol) break;  // выход при сходимости
        }
        step(state, H_old, H_new, M_new); // фиксируем состояния реле только после сходимости
        H_new_out = H_new; M_new_out = M_new;
    }

    // FIX-HC: согласованное начальное состояние для exact (реле с alpha <= 0 включены, как прежний 1-й шаг при H = 0)
    void init_exact(double* s) const {
        for (int k = 0; k < n_hyst; ++k) s[k] = (alpha_k[k] <= 0) ? 1.0 : -1.0;
    }
    long double M_of(const double* s) const {
        long double M = 0.0;
        for (int k = 0; k < n_hyst; ++k) M += weight_k[k] * (long double)s[k];
        return M;
    }
    // FIX-HC: энергосогласованный неявный шаг (preisach_solver=exact; numpy-копия -- preisach_ref.PreisachFast.
    // implicit_step_exact). Решается F(H) = (1 + leak) H - b + 4 pi (M(H) - M_old) = 0, b = H_old - rhs_extra,
    // где M(H) -- правило реле с направлением sign(H - H_old). F монотонна (M(H) не убывает), поэтому корень
    // ищется последовательным проходом по реле в порядке alpha (подъём) / beta (спад). Если корень попадает на
    // скачок M (реле на пороге), это реле переключается ЧАСТИЧНО: s in (-1, 1), так что F = 0 точно; тогда
    // невязка F_res = 0 (до округления) и мощность «численного источника» P_num исчезает. При n_hyst -> inf
    // это та же модель Прейзаха. Инвариант состояния: реле с alpha < H включены, с beta > H выключены.
    // Веса одинаковы (Ms/n_hyst) -> 8 pi w -- константа.
    void implicit_step_exact(double* s, long double H_old, long double M_old, long double rhs_extra,
                             long double leak_coef, long double& H_new_out, long double& M_new_out) const {
        const long double a1 = 1.0L + leak_coef, b = H_old - rhs_extra;
        const long double c8 = 8 * M_PI * weight_k[0];
        long double H = b / a1, acc = 0.0L;
        if (H >= H_old) {   // подъём: реле с alpha <= H включаются
            int p = (int)(std::lower_bound(alA.begin(), alA.end(), H_old) - alA.begin());
            for (; p < n_hyst; ++p) {
                const int k = ordA[p];
                const long double al = alpha_k[k];
                if (al > H) break;
                const long double d = 0.5L * (1.0L - (long double)s[k]);   // доля «выключенного» реле
                if (!(d > 0)) continue;
                const long double Fm = a1 * al - b + c8 * acc;              // <= 0
                const long double Fp = Fm + c8 * d;
                if (Fp >= 0) {                                              // корень на скачке: частично
                    const long double f = -Fm / (c8 * d);
                    s[k] = (double)((long double)s[k] + f * (1.0L - (long double)s[k]));
                    H = al;
                    break;
                }
                acc += d; s[k] = 1.0; H = (b - c8 * acc) / a1;
            }
        } else {            // спад: реле с beta >= H выключаются
            int p = (int)(std::lower_bound(beB.begin(), beB.end(), H_old,
                                           [](long double x, long double v) { return x > v; }) - beB.begin());
            for (; p < n_hyst; ++p) {
                const int k = ordB[p];
                const long double be = beta_k[k];
                if (be < H) break;
                const long double u = 0.5L * (1.0L + (long double)s[k]);   // доля «включённого» реле
                if (!(u > 0)) continue;
                const long double Fm = a1 * be - b - c8 * acc;              // >= 0
                const long double Fp = Fm - c8 * u;
                if (Fp <= 0) {
                    const long double f = Fm / (c8 * u);
                    s[k] = (double)((long double)s[k] - f * (1.0L + (long double)s[k]));
                    H = be;
                    break;
                }
                acc += u; s[k] = -1.0; H = (b + c8 * acc) / a1;
            }
        }
        H_new_out = H;
        M_new_out = M_of(s);
        (void)M_old;
    }
};

// ============================================================================
// PreisachEngine2D -- детерминированная сеточная реализация классического
// 2D оператора Прейзаха: пары (hc_i, hi_j), alpha=hi+hc, beta=hi-hc,
// вес w_ij = exp(-z_hc^2/2)*exp(-z_hi^2/2), нормировка sum w = Ms.
//
// FIX (память): в оригинале на КАЖДУЮ ячейку феррита хранился std::vector<int8_t>
//   из n_grid^2 элементов, в каждой итерации Ньютона делалась его копия, а сам
//   движок хранил 3 массива long double по n_grid^2. При n_grid = n_hyst_pr =
//   2001 это 4 004 001 пар на ячейку. Теперь:
//     * alpha/beta/weight НЕ хранятся (вычисляются из сеток hc, hi тем же
//       выражением -> те же значения);
//     * состояние -- либо бит-упаковка (PR2D_BITS), либо одно целое на строку
//       (PR2D_ROWS, см. описание enum выше);
//     * копия состояния в итерациях Ньютона удалена.
// FIX (индексация): n_pairs и индексы пар -- int64_t (в оригинале int; при
//   n_grid > 46340 n_grid*n_grid переполнял int -> UB/выход за границы).
// ============================================================================
struct PreisachEngine2D {
    long double Ms;
    int n_grid;        // разрешение сетки по каждой из осей (hc, hi)
    int64_t n_pairs;   // n_grid*n_grid (FIX: int64_t)
    std::vector<long double> hc_grid, hi_grid, w_hc, w_hi;
    long double scale;             // Ms / wsum; вес пары = (w_hc[i]*w_hi[j])*scale (как в оригинале)
    std::vector<long double> S_hi; // префиксные суммы w_hi (для PR2D_ROWS)
    long double S_tot;
    long double hi_lo, dhi;

    PreisachEngine2D(long double Ms_, long double Hc_mean, long double Hc_sigma,
                      long double Hb_sigma, int n_grid_)
        : Ms(Ms_), n_grid(n_grid_)
    {
        // FIX: проверки входа (n_grid<1 -> пустая сетка и деление на wsum=0;
        // sigma<=0 -> деление на ноль в gauss -> NaN-веса).
        if (n_grid < 1) throw std::invalid_argument("Preisach2D: n_grid должно быть >= 1");
        if (n_grid > 1000000) throw std::invalid_argument("Preisach2D: n_grid слишком велико (>1e6)");
        if (!(Hc_sigma > 0) || !(Hb_sigma > 0))
            throw std::invalid_argument("Preisach2D: Hc_sigma_pr и Hb_sigma_pr должны быть > 0");
        n_pairs = (int64_t)n_grid * (int64_t)n_grid;

        long double hc_lo = std::max((long double)0.0, Hc_mean - 4*Hc_sigma);
        long double hc_hi = Hc_mean + 4*Hc_sigma;
        hi_lo = -4*Hb_sigma; long double hi_hi = 4*Hb_sigma;
        hc_grid.resize(n_grid); hi_grid.resize(n_grid);
        for (int i = 0; i < n_grid; ++i) {
            long double f = (n_grid > 1) ? (long double)i/(n_grid-1) : 0.0;
            hc_grid[i] = hc_lo + (hc_hi-hc_lo)*f;
            hi_grid[i] = hi_lo + (hi_hi-hi_lo)*f;
        }
        dhi = (n_grid > 1) ? (hi_hi - hi_lo)/(n_grid - 1) : 0.0;
        auto gauss = [](long double x, long double mu, long double sigma) {
            long double z = (x-mu)/sigma;
            return std::exp((long double)(-0.5)*z*z);
        };
        w_hc.resize(n_grid); w_hi.resize(n_grid);
        for (int i = 0; i < n_grid; ++i) w_hc[i] = gauss(hc_grid[i], Hc_mean, Hc_sigma);
        for (int j = 0; j < n_grid; ++j) w_hi[j] = gauss(hi_grid[j], 0.0, Hb_sigma);
        // wsum накапливается в том же порядке (i внешний, j внутренний) и тем же
        // разбиением на операторы, что в оригинале (w = w_hc*w_hi; wsum += w).
        long double wsum = 0.0;
        for (int i = 0; i < n_grid; ++i)
            for (int j = 0; j < n_grid; ++j) {
                long double w = w_hc[i] * w_hi[j];
                wsum += w;
            }
        scale = Ms / wsum;
        S_hi.assign(n_grid + 1, 0.0);
        for (int j = 0; j < n_grid; ++j) S_hi[j+1] = S_hi[j] + w_hi[j];
        S_tot = S_hi[n_grid];
    }

    // ---------------- PR2D_BITS: бит-упакованное состояние ----------------
    static size_t bit_words(int64_t n_pairs_) { return (size_t)((n_pairs_ + 63) / 64); }
    static inline bool get_bit(const uint64_t* st, int64_t k) { return (st[k >> 6] >> (k & 63)) & 1ULL; }
    static inline void set_bit(uint64_t* st, int64_t k, bool v) {
        if (v) st[k >> 6] |= (1ULL << (k & 63)); else st[k >> 6] &= ~(1ULL << (k & 63));
    }
    // commit=false -- пробное вычисление (state не меняется), commit=true -- фиксация.
    // Порядок суммирования M идентичен оригинальному step() (k = i*n_grid + j).
    long double eval_bits(uint64_t* st, long double H_old, long double H_new, bool commit) const {
        bool rising = H_new >= H_old;
        long double M = 0.0;
        int64_t k = 0;
        for (int i = 0; i < n_grid; ++i) {
            const long double hc = hc_grid[i];
            const long double wh = w_hc[i];
            for (int j = 0; j < n_grid; ++j, ++k) {
                bool s = get_bit(st, k);
                const long double hi = hi_grid[j];
                const long double alpha = hi + hc, beta = hi - hc;
                if (rising) { if (H_new >= alpha) s = true; }
                else        { if (H_new <= beta)  s = false; }
                if (commit) set_bit(st, k, s);
                long double w = wh * w_hi[j];
                w = w * scale;
                M += w * (s ? 1 : -1);
            }
        }
        return M;
    }

    // ---------------- PR2D_ROWS: одно целое K_i на строку ----------------
    // Число j с H >= hi_j + hc_i (реле, включённые ростом поля до H).
    inline int count_up(int i, long double H) const {
        const long double hc = hc_grid[i];
        int g = 0;
        if (dhi > 0) {
            long double x = (H - hc - hi_lo) / dhi;
            if (!(x > -1)) g = 0;                  // также ловит NaN
            else if (x >= n_grid) g = n_grid;
            else g = (int)std::floor(x) + 1;
            g = std::max(0, std::min(n_grid, g));
        }
        // точная коррекция теми же сравнениями, что в оригинале
        while (g < n_grid && H >= hi_grid[g] + hc) ++g;
        while (g > 0 && !(H >= hi_grid[g-1] + hc)) --g;
        return g;
    }
    // Наименьшее j с H <= hi_j - hc_i (реле, выключаемые спадом поля до H).
    inline int first_dn(int i, long double H) const {
        const long double hc = hc_grid[i];
        int g = n_grid;
        if (dhi > 0) {
            long double x = (H + hc - hi_lo) / dhi;
            if (!(x > 0)) g = 0;                   // также ловит NaN
            else if (x >= n_grid) g = n_grid;
            else g = (int)std::ceil(x);
            g = std::max(0, std::min(n_grid, g));
        }
        while (g > 0 && H <= hi_grid[g-1] - hc) --g;
        while (g < n_grid && !(H <= hi_grid[g] - hc)) ++g;
        return g;
    }
    long double eval_rows(int32_t* K, long double H_old, long double H_new, bool commit) const {
        bool rising = H_new >= H_old;
        long double acc = 0.0;
        for (int i = 0; i < n_grid; ++i) {
            int k = K[i];
            int kn = rising ? std::max(k, count_up(i, H_new)) : std::min(k, first_dn(i, H_new));
            if (commit) K[i] = kn;
            acc += w_hc[i] * (2*S_hi[kn] - S_tot);
        }
        return acc * scale;
    }

    long double eval(uint64_t* st, long double H_old, long double H_new, bool commit) const {
        return eval_bits(st, H_old, H_new, commit);
    }
    long double eval(int32_t* K, long double H_old, long double H_new, bool commit) const {
        return eval_rows(K, H_old, H_new, commit);
    }

    // Интерфейс идентичен PreisachEngine::implicit_step -- прямая замена.
    // StateT = uint64_t (PR2D_BITS) или int32_t (PR2D_ROWS).
    template <class StateT>
    void implicit_step(StateT* state, long double H_old, long double M_old,
                        long double rhs_extra, long double leak_coef, int n_iter,
                        long double& H_new_out, long double& M_new_out) const {
        long double H_new = H_old - rhs_extra;
        long double M_new = M_old;
        const long double tol = 1e-10;
        for (int it = 0; it < n_iter; ++it) {
            M_new = eval(state, H_old, H_new, false);   // FIX/PERF: без копии состояния
            long double F = H_new - H_old + 4*M_PI*(M_new - M_old) + leak_coef*H_new + rhs_extra;
            long double dM_dH = (M_new - M_old) / (H_new - H_old + 1e-15);
            if (dM_dH != dM_dH && M_new == M_old) dM_dH = 0.0L;   // FIX-HC2: 0/0 (H_new - H_old == -1e-15) -> NaN и blow-up; иначе как было
            long double denom = 1.0 + 4*M_PI*dM_dH + leak_coef;
            long double damping = 0.5;  // коэффициент демпфирования
            long double delta = F / denom;
            H_new -= damping * delta;

            if (std::abs(delta) < tol) break;  // выход при сходимости
        }
        M_new = eval(state, H_old, H_new, true);
        H_new_out = H_new; M_new_out = M_new;
    }

    // ---------------- FIX-HC2: preisach_solver=exact (энергосогласованный неявный шаг) ----------------
    // numpy-копия -- preisach_ref.Preisach2DFast.implicit_step_exact; построчная Python-копия -- tests/test_hyst_check.py.
    // Состояние строки i: реле j < K[i] включены (+1), реле j = K[i] включено на долю fr[i] in [0, 1) (s = 2 fr - 1),
    // реле j > K[i] выключены (-1). Такая структура («префикс + одно дробное реле») сохраняется: при подъёме поля
    // частично включается первое выключенное реле строки, при спаде частично выключается последнее включённое
    // (alpha_ij, beta_ij монотонны по j). Для PR2D_BITS то же состояние хранится битами (j < K_i) + fr.
    // Уравнение шага: F(H) = (1 + leak) H - b + 4 pi (M(H) - M_old) = 0, b = H_old - rhs_extra; M(H) -- кусочно-
    // постоянная лестница по порогам alpha_ij = hi_j + hc_i (подъём, H >= H_old) или beta_ij = hi_j - hc_i (спад),
    // F монотонна. Кандидаты -- реле с порогом между H_old и b/(1 + leak) (O(n_grid): count_up/first_dn -- O(1)
    // на строку); они обходятся в порядке возрастания alpha (подъём) или убывания beta (спад), при равных порогах --
    // по возрастанию i. Если корень на скачке, реле на пороге переключается ЧАСТИЧНО: F = 0 до округления,
    // P_num = 0. Стоимость шага O(n_grid + m log m), m -- число переключаемых за шаг реле.
    struct ExCand { long double thr, dF, d; int i, j; };
    void init_exact(int32_t* K, double* fr) const {   // реле с alpha <= 0 включены (как прежний 1-й шаг при H = 0)
        for (int i = 0; i < n_grid; ++i) { K[i] = count_up(i, 0.0L); fr[i] = 0.0; }
    }
    long double M_exact(const int32_t* K, const double* fr) const {   // rows: M = scale sum_i w_hc (2 S_i - S_tot)
        long double acc = 0.0;
        for (int i = 0; i < n_grid; ++i) {
            const int k = K[i];
            long double s = S_hi[k];
            if (k < n_grid && fr[i] != 0.0) s += (long double)fr[i] * w_hi[k];
            acc += w_hc[i] * (2*s - S_tot);
        }
        return acc * scale;
    }
    void exact_core(int32_t* K, double* fr, long double H_old, long double rhs_extra, long double leak_coef,
                    long double& H_out) const {
        const long double a1 = 1.0L + leak_coef, b = H_old - rhs_extra;
        const long double c8 = 8 * M_PI * scale;
        long double H = b / a1;
        const bool rising = (H >= H_old);
        static thread_local std::vector<ExCand> cand;
        cand.clear();
        for (int i = 0; i < n_grid; ++i) {
            if (rising) {
                const int cu = count_up(i, H);
                for (int j = K[i]; j < cu; ++j) {
                    const long double d = (j == K[i]) ? 1.0L - (long double)fr[i] : 1.0L;   // доля «выключенного»
                    if (!(d > 0)) continue;
                    cand.push_back({hi_grid[j] + hc_grid[i], c8 * (w_hc[i] * w_hi[j]) * d, d, i, j});
                }
            } else {
                const int fd = first_dn(i, H);
                const int top = (fr[i] > 0) ? K[i] : K[i] - 1;
                for (int j = top; j >= fd; --j) {
                    const long double u = (j == K[i]) ? (long double)fr[i] : 1.0L;          // доля «включённого»
                    if (!(u > 0)) continue;
                    cand.push_back({hi_grid[j] - hc_grid[i], c8 * (w_hc[i] * w_hi[j]) * u, u, i, j});
                }
            }
        }
        if (rising) std::sort(cand.begin(), cand.end(), [](const ExCand& x, const ExCand& y) {
                        return x.thr < y.thr || (x.thr == y.thr && x.i < y.i); });
        else        std::sort(cand.begin(), cand.end(), [](const ExCand& x, const ExCand& y) {
                        return x.thr > y.thr || (x.thr == y.thr && x.i < y.i); });
        long double acc = 0.0L;
        for (const ExCand& c : cand) {
            if (rising) {
                if (c.thr > H) break;
                const long double Fm = a1 * c.thr - b + acc, Fp = Fm + c.dF;     // Fm <= 0
                if (Fp >= 0) {                                                   // корень на скачке: частично
                    const long double f = std::min(1.0L, std::max(0.0L, -Fm / c.dF));
                    const long double fn = (long double)fr[c.i] + f * c.d;
                    if (fn >= 1) { K[c.i] = c.j + 1; fr[c.i] = 0.0; } else { K[c.i] = c.j; fr[c.i] = (double)fn; }
                    H = c.thr;
                    break;
                }
                acc += c.dF; K[c.i] = c.j + 1; fr[c.i] = 0.0; H = (b - acc) / a1;
            } else {
                if (c.thr < H) break;
                const long double Fm = a1 * c.thr - b - acc, Fp = Fm - c.dF;     // Fm >= 0
                if (Fp <= 0) {
                    const long double f = std::min(1.0L, std::max(0.0L, Fm / c.dF));
                    const long double fn = c.d * (1.0L - f);
                    if (fn >= 1) { K[c.i] = c.j + 1; fr[c.i] = 0.0; } else { K[c.i] = c.j; fr[c.i] = (double)fn; }
                    H = c.thr;
                    break;
                }
                acc += c.dF; K[c.i] = c.j; fr[c.i] = 0.0; H = (b + acc) / a1;
            }
        }
        H_out = H;
    }
    // PR2D_ROWS
    void implicit_step_exact(int32_t* K, double* fr, long double H_old, long double M_old, long double rhs_extra,
                             long double leak_coef, long double& H_new_out, long double& M_new_out) const {
        exact_core(K, fr, H_old, rhs_extra, leak_coef, H_new_out);
        M_new_out = M_exact(K, fr);
        (void)M_old;
    }
    // PR2D_BITS: то же состояние битами; K_i = число ведущих единиц строки, M -- суммой в порядке k = i*n_grid + j
    void bits_to_rows(const uint64_t* st, int32_t* K) const {
        for (int i = 0; i < n_grid; ++i) {
            const int64_t k0 = (int64_t)i * n_grid;
            int g = 0;
            while (g < n_grid && get_bit(st, k0 + g)) ++g;
            K[i] = g;
        }
    }
    void rows_to_bits(const int32_t* K, uint64_t* st) const {
        for (int i = 0; i < n_grid; ++i) {
            const int64_t k0 = (int64_t)i * n_grid;
            for (int j = 0; j < n_grid; ++j) set_bit(st, k0 + j, j < K[i]);
        }
    }
    long double M_exact_bits(const uint64_t* st, const double* fr) const {
        long double M = 0.0;
        int64_t k = 0;
        for (int i = 0; i < n_grid; ++i) {
            const long double wh = w_hc[i];
            bool first_off = true;
            for (int j = 0; j < n_grid; ++j, ++k) {
                long double s = get_bit(st, k) ? 1.0L : -1.0L;
                if (s < 0 && first_off) { first_off = false; if (fr[i] != 0.0) s = 2.0L * (long double)fr[i] - 1.0L; }
                long double w = wh * w_hi[j];
                w = w * scale;
                M += w * s;
            }
        }
        return M;
    }
    void init_exact(uint64_t* st, double* fr) const {
        std::vector<int32_t> K(n_grid);
        init_exact(K.data(), fr);
        rows_to_bits(K.data(), st);
    }
    void implicit_step_exact(uint64_t* st, double* fr, long double H_old, long double M_old, long double rhs_extra,
                             long double leak_coef, long double& H_new_out, long double& M_new_out) const {
        static thread_local std::vector<int32_t> K;
        K.resize(n_grid);
        bits_to_rows(st, K.data());
        exact_core(K.data(), fr, H_old, rhs_extra, leak_coef, H_new_out);
        rows_to_bits(K.data(), st);
        M_new_out = M_exact_bits(st, fr);
        (void)M_old;
    }
};

// ---------------- помощники бинарной сериализации (чекпойнты) ----------------
template <class T>
static bool ck_write_vec(FILE* f, const std::vector<T>& v) {
    uint64_t n = v.size();
    if (fwrite(&n, sizeof(n), 1, f) != 1) return false;
    if (n && fwrite(v.data(), sizeof(T), n, f) != n) return false;
    return true;
}
template <class T>
static bool ck_read_vec(FILE* f, std::vector<T>& v) {
    uint64_t n = 0;
    if (fread(&n, sizeof(n), 1, f) != 1) return false;
    if (n != v.size()) return false;   // размер обязан совпасть с текущей конфигурацией
    if (n && fread(v.data(), sizeof(T), n, f) != n) return false;
    return true;
}
template <class T>
static bool ck_write_pod(FILE* f, const T& x) { return fwrite(&x, sizeof(T), 1, f) == 1; }
template <class T>
static bool ck_read_pod(FILE* f, T& x) { return fread(&x, sizeof(T), 1, f) == 1; }

// ----------------------------------------------------------------------------
// GAP: хук поправки тензора напряжений (README §12.6).
// Поля в узле A-сетки i на границе зазора (side = +1: x = +a, -1: x = -a; side = 0 -- внутренний
// узел, используется для поправки плотности импульса) в момент t = t_n (после шага):
//   E    = E^n                                 (узел, время t)
//   H    = (H^{n-1/2} + H^{n+1/2})/2, среднее двух соседних B-узлов (узел, время t)
//   dE/dt = (E^n - E^{n-1})/dt                 (время t - dt/2)
//   dH/dt = (H^{n+1/2} - H^{n-1/2})/dt         (среднее по соседним B-узлам, время t)
// (здесь индексы времени отсчитаны от t: в коде после шага E -> t, H -> t + dt/2.)
// ----------------------------------------------------------------------------
struct GapPointFields {
    int side; long double x, t, dt;
    long double Ey, Ez, Hy, Hz;
    long double dEy_dt, dEz_dt, dHy_dt, dHz_dt;
};
// GAP: поправка Delta T_xx (поток импульса) в точке; по умолчанию 0.
static inline long double extra_stress_xx(const GapPointFields& q, int tensor_correction) {
    if (tensor_correction != TC_USER) return 0.0;
    // TODO(user): подставить Delta T_xx(E, H, dE/dt, dH/dt) из результата теоретической задачи
    //   ponderomotive_forces/NOTE_delta_T_dynamic_2026-11-29.md (вывод Delta_ik).
    //   Единицы кода: c = 1, гауссовы поля; T_xx = (E^2 + H^2)/(8 pi). Например, для члена вида
    //   alpha * (E x dH/dt)_x:  return alpha * (q.Ey*q.dHz_dt - q.Ez*q.dHy_dt) / (8*M_PI);
    (void)q;
    return 0.0;
}
// GAP: поправка Delta g_x плотности импульса (интегрируется по зазору); по умолчанию 0.
// Если теория меняет T_ik в вакууме, то для сохранения d/dt int g + [T_xx] = 0 должна меняться и g;
// диагностика считает R_corr = D_T_corr - D_g_corr с обеими поправками.
static inline long double extra_momentum_x(const GapPointFields& q, int tensor_correction) {
    if (tensor_correction != TC_USER) return 0.0;
    // TODO(user): Delta g_x из ponderomotive_forces/NOTE_delta_T_dynamic_2026-11-29.md.
    (void)q;
    return 0.0;
}

// USERFORCE: вклады в силу за один шаг по одной области (README §13.4). Все величины -- на единицу площади,
// c = 1, знак: проекция на +x. je -- (1/c) j_e x B; jm -- -(1/c) j_m x D (знак Минковского/«−»);
// fe, fm -- дискретные -E^2 grad(eps)/8pi и -H^2 grad(mu)/8pi (грани и, для нелинейного M, секущая mu в объёме);
// dyn -- f_dyn = (1/c) dP/dt x B - (1/c) dM/dt x D; pec -- давление на идеальный проводник на краю области;
// jump -- -[Pi_xx] на грани x = -a или x = +a для выбранной формы тензора (user_force_jump_tensor).
struct UFSide {
    long double je = 0, jm = 0, fe = 0, fm = 0, dyn = 0, pec = 0, jump = 0;
};
enum { UFJ_EH = 0, UFJ_M = 1, UFJ_EB = 2 };

struct MenDriveSim {
    int N;
    long double a, h_l, h_r, dx, dt;
    int ferrite_model;   // 0='JA', 1='LLG', 2='Hybrid', 3='Preisach', 4='Preisach2D'
    int excitation_mode; // 0 ='magnetic_right' (jm_z_right, TE) - MenDrive_qnm-mode3_jm_z_TE.ipynb
                         // 1 ='electric_left'  (je_y_left,  TE) - MenDrive_qnm.ipynb (driving_mode_1)
                         // MODE: 2..7 -- новые режимы (см. enum EXC_*), напр. 2 = je_z_left (TM, mode2)
    int n_newton;

    std::vector<long double> xA, xB;
    std::vector<uint8_t> leftA, rightA, leftB, rightB;
    int iL_A, iR_A, n_fer, n_left;
    std::vector<int> fer_cells;   // PERF: глобальные индексы ячеек феррита (тот же порядок, что fi)

    std::vector<long double> Ca_e, Cb_e, src_mag_B, src_el_A, Ey, Ez, Hy, Hz;
    long double t;
    std::vector<long double> sigma_e_profile;  // диагностика: sigma_e(x) на A-сетке

    std::vector<long double> M_irr, M_field;          // JA
    std::vector<Vec3> M_llg;                          // LLG
    std::vector<long double> hyb_M_irr, hyb_M_field;  // Hybrid (внутренний JA)
    std::vector<Vec3> hyb_M;                          // Hybrid (LLG-часть)
    std::vector<long double> last_HzJA;               // Hybrid (неискажённое поле)

    std::unique_ptr<JAEngine> ja;
    std::unique_ptr<LLGEngine> llg;
    std::unique_ptr<PreisachEngine> pr;                 // Preisach
    std::unique_ptr<PreisachEngine2D> pr2d;             // Preisach 2D
    std::vector<std::vector<int8_t>> pr_state;          // Preisach (состояния гистеронов; теперь только 1D)
    std::vector<std::vector<uint64_t>> pr2d_bits;       // FIX: Preisach2D, PR2D_BITS (1 бит на пару)
    std::vector<std::vector<int32_t>> pr2d_rows;        // FIX: Preisach2D, PR2D_ROWS (K_i на строку)
    std::vector<std::vector<double>> pr2d_fr;           // FIX-HC2: Preisach2D, preisach_solver=exact (доля реле K_i строки i)
    int pr2d_algo;
    std::vector<long double> pr_M;                      // Preisach (намагниченность)
    std::vector<std::vector<double>> pr_sx;             // FIX-HC: Preisach, preisach_solver=exact (дробные состояния реле)
    long double sigma_m_leak_pr;                        // Preisach (утечка энергии в стенку)
    long double p_mag_dynamics;  // диагностика: H*dM/dt за последний шаг (энергия к намагниченности)
    long double p_num_residual;  // DIAG: мощность «численного источника» из невязки неявного шага

    // PERF: рабочие буферы шага (в оригинале выделялись заново на каждом шаге)
    std::vector<long double> j_e_y_A, j_m_z_B, Ey_new, Ez_new, rotE_z, Hz_new, Hy_new;
    std::vector<long double> p_cell, pnum_cell;
    int n_threads;
    std::unique_ptr<ParallelPool> pool;

    // MODE: поляризация и обобщённые источники
    ModeOptions mo;
    int polarization;            // фактическая: POL_TE / POL_TM / POL_BOTH
    bool upd_TE, upd_TM;         // какие пары (Ey,Hz) / (Ez,Hy) обновляются в step_once
    bool has_jey, has_jez, has_jmy, has_jmz;   // какой ток возбуждается
    bool hy_custom;              // Hy обновляется с mu_yy/sigma_m/jm_y (иначе -- исходная формула)
    bool energy_weighted;        // DIAG: field_energy учитывает eps/mu стенок
    long double sigma_m_lin;     // Linear: магнитная проводимость феррита (= sigma_m_leak)
    std::string mode_note;       // MODE: пояснения/предупреждения для печати в main.cpp
    std::vector<long double> src_A_c, src_A_s, src_B_c, src_B_s;  // огибающая*cos/sin(k xi) на A/B-сетке
    std::vector<long double> Cj_e;                                  // коэффициент при je в обновлении E
    std::vector<long double> Chy_a, Chy_b, Chz_a, Chz_b;            // Hy: все ячейки; Hz: Linear-феррит
    std::vector<long double> j_e_z_A, j_m_y_B;                      // новые компоненты токов
    std::vector<long double> mu_yy_B, mu_zz_B, eps_A;               // DIAG/FIELDS: проницаемости на сетках
    // WAVE/PULSE
    bool wf_custom = false;      // false -> прежняя формула sin (бит-в-бит)
    long double wf_scale = 1.0;  // нормировка формы (rms или peak)
    long double wf_rms = 0.0, wf_peak = 0.0, wf_mean = 0.0;   // после нормировки (для печати)
    // GAP
    int gap_iL = 0, gap_iR = 0;  // узлы A-сетки -- границы зазора для точного тождества
    bool gap_exact = false;      // все узлы [gap_iL, gap_iR] -- вакуум (Ca=1, без источника)

    // bias_orientation: 0='none', 1='x', 2='y', 3='z', 4='parallel'
    MenDriveSim(int N_, long double a_, long double h_l_, long double h_r_, long double dt_frac,
                int excitation_mode_, int ferrite_model_, int bias_orientation, long double H0_bias,
                long double sigma_m_leak, long double sigma_e_left, long double sigma_e_ferrite,
                long double Ms, long double a_JA, long double alpha_JA, long double k_JA, long double c_JA,
                int n_sub, int n_fp, int n_newton_,
                long double Ms_llg, long double gamma_llg, long double alpha_llg, long double skin_depth,
                int n_hyst_pr, long double Hc_mean_pr, long double Hc_sigma_pr, long double Hb_sigma_pr,
                long double sigma_m_leak_pr_, int pr2d_algo_ = PR2D_BITS, int n_threads_ = 1,
                const ModeOptions& mo_ = ModeOptions())
        : N(N_), a(a_), h_l(h_l_), h_r(h_r_),
          ferrite_model(ferrite_model_), excitation_mode(excitation_mode_), n_newton(n_newton_),
          pr2d_algo(pr2d_algo_), sigma_m_leak_pr(sigma_m_leak_pr_), n_threads(std::max(1, n_threads_)),
          mo(mo_)
    {
        // FIX: проверка входа (N<2 -> выход за границы в step_once).
        if (N < 2) throw std::invalid_argument("N должно быть >= 2");
        if (ferrite_model < JA || ferrite_model > Linear) throw std::invalid_argument("неизвестный ferrite_model");
        // MODE: проверка новых параметров
        if (excitation_mode < 0 || excitation_mode >= EXC_COUNT) throw std::invalid_argument("неизвестный excitation_mode");
        if (mo.polarization < POL_AUTO || mo.polarization > POL_BOTH) throw std::invalid_argument("неизвестная polarization");
        if (!(mo.eps_left > 0) || !(mo.eps_ferrite > 0) || !(mo.mu_yy_lin > 0) || !(mo.mu_zz_lin > 0))
            throw std::invalid_argument("eps_left, eps_ferrite, mu_yy_lin, mu_zz_lin должны быть > 0");
        if (!(skin_depth > 0)) throw std::invalid_argument("skin_depth должна быть > 0");
        if (pr2d_algo != PR2D_BITS && pr2d_algo != PR2D_ROWS) throw std::invalid_argument("неизвестный pr2d_algo");

        long double x_min = -(a + h_l), x_max = (a + h_r);
        dx = (x_max - x_min) / N; dt = dt_frac * dx;
        // SYNC: явный шаг по времени (period_sync=1 в main.cpp: dt = T/spp <= dt_frac*dx, устойчивость не хуже)
        if (mo.dt_override > 0) dt = mo.dt_override;
        if (mo.ramp_shape != 0 && mo.ramp_shape != 1) throw std::invalid_argument("неизвестный ramp_shape");

        xA.resize(N+1); xB.resize(N);
        leftA.resize(N+1); rightA.resize(N+1); leftB.resize(N); rightB.resize(N);
        for (int i = 0; i <= N; ++i) { xA[i] = x_min + dx*i; leftA[i] = xA[i] < -a; rightA[i] = xA[i] > a; }
        for (int i = 0; i < N; ++i) { xB[i] = x_min + dx*(i + 0.5); leftB[i] = xB[i] < -a; rightB[i] = xB[i] > a; }

        iL_A = 0; iR_A = 0;
        long double bestL = 1e300, bestR = 1e300;
        for (int i = 0; i <= N; ++i) {
            long double dl = std::fabs(xA[i] + a); if (dl < bestL) { bestL = dl; iL_A = i; }
            long double dr = std::fabs(xA[i] - a); if (dr < bestR) { bestR = dr; iR_A = i; }
        }
        n_fer = 0; for (int i = 0; i < N; ++i) if (rightB[i]) n_fer++;
        n_left = 0; for (int i = 0; i < N; ++i) if (leftB[i]) n_left++;
        fer_cells.clear(); for (int i = 0; i < N; ++i) if (rightB[i]) fer_cells.push_back(i);

        if (ferrite_model == JA) {
            long double H0_eff = (bias_orientation == 4 || bias_orientation == 3) ? H0_bias : 0.0;
            ja.reset(new JAEngine(Ms, a_JA, alpha_JA, k_JA, c_JA, sigma_m_leak, H0_eff, n_sub, n_fp));
        } else if (ferrite_model == LLG) {
            int axis = (bias_orientation >= 1 && bias_orientation <= 3) ? bias_orientation : 0;
            llg.reset(new LLGEngine(Ms_llg, gamma_llg, alpha_llg, H0_bias, axis));
        } else if (ferrite_model == Hybrid) {
            ja.reset(new JAEngine(Ms, a_JA, alpha_JA, k_JA, c_JA, sigma_m_leak, 0.0, n_sub, n_fp));
            int axis = (bias_orientation >= 1 && bias_orientation <= 3) ? bias_orientation : 0;
            llg.reset(new LLGEngine(Ms_llg, gamma_llg, alpha_llg, H0_bias, axis));
        } else if (ferrite_model == Preisach) {
            pr.reset(new PreisachEngine(Ms, Hc_mean_pr, Hc_sigma_pr, Hb_sigma_pr, n_hyst_pr));
        } else if (ferrite_model == Preisach2D) {
            // NOTE: как и в оригинале, для Preisach2D параметр n_hyst_pr трактуется
            // как n_grid (число узлов сетки по КАЖДОЙ оси) -> n_grid^2 пар!
            // n_hyst_pr=2001 (типичное значение для 1D Preisach) даёт 4 004 001 пар.
            pr2d.reset(new PreisachEngine2D(Ms, Hc_mean_pr, Hc_sigma_pr, Hb_sigma_pr, n_hyst_pr));
        }
        // MODE: Linear -- без движка, B = mu*H, магнитная проводимость sigma_m_leak
        sigma_m_lin = (ferrite_model == Linear) ? sigma_m_leak : 0.0;

        Ca_e.resize(N+1); Cb_e.resize(N+1); sigma_e_profile.resize(N+1);
        Cj_e.resize(N+1); eps_A.resize(N+1);
        for (int i = 0; i <= N; ++i) {
            long double sig = leftA[i] ? sigma_e_left : (rightA[i] ? sigma_e_ferrite : 0.0);
            // MODE: eps стенок (по умолчанию 1 -> те же выражения, что в исходном ядре)
            long double ep = leftA[i] ? mo.eps_left : (rightA[i] ? mo.eps_ferrite : (long double)1.0);
            Ca_e[i] = (ep - 2*M_PI*sig*dt) / (ep + 2*M_PI*sig*dt);
            Cb_e[i] = (dt/dx) / (ep + 2*M_PI*sig*dt);
            Cj_e[i] = mo.src_sigma_fix ? dt*4*M_PI / (ep + 2*M_PI*sig*dt) : dt*4*M_PI;
            sigma_e_profile[i] = sig;
            eps_A[i] = ep;
        }
        src_mag_B.resize(N); src_el_A.resize(N+1);
        for (int i = 0; i < N; ++i) src_mag_B[i] = rightB[i] ? std::exp(-(xB[i]-a)/skin_depth) : 0.0;
        for (int i = 0; i <= N; ++i) src_el_A[i] = leftA[i] ? std::exp(-(-a-xA[i])/skin_depth) : 0.0;

        // MODE: обобщённый источник. Огибающая exp(-xi/delta) в той стенке, где задан ток;
        // xi = x - a (правая) или xi = -a - x (левая) -- те же выражения, что src_mag_B/src_el_A.
        // Электрический ток живёт на A-сетке (узлы E), магнитный -- на B-сетке (узлы H).
        // С фазой: j(x,t) = amp*ramp*exp(-xi/delta)*sin(w t - k xi); комплексная амплитуда
        // (конвенция ноутбуков exp(-i w t)) j~ = i*amp*exp(i K xi), K = k + i/delta, т.е.
        // exp(+iK(x-a)) справа и exp(-iK(x+a)) слева -- анзацы ячеек 47/48 ноутбуков.
        has_jey = !exc_is_magnetic(excitation_mode) && !exc_is_z(excitation_mode);
        has_jez = !exc_is_magnetic(excitation_mode) &&  exc_is_z(excitation_mode);
        has_jmy =  exc_is_magnetic(excitation_mode) && !exc_is_z(excitation_mode);
        has_jmz =  exc_is_magnetic(excitation_mode) &&  exc_is_z(excitation_mode);
        {
            const bool right = exc_is_right(excitation_mode);
            src_A_c.assign(N+1, 0.0); src_A_s.assign(N+1, 0.0); src_B_c.assign(N, 0.0); src_B_s.assign(N, 0.0);
            for (int i = 0; i <= N; ++i) {
                bool in = right ? (bool)rightA[i] : (bool)leftA[i];
                if (!in) continue;
                long double xi = right ? (xA[i]-a) : (-a-xA[i]);
                long double env = right ? std::exp(-(xA[i]-a)/skin_depth) : std::exp(-(-a-xA[i])/skin_depth);
                src_A_c[i] = (mo.src_k_phase != 0) ? env*std::cos(mo.src_k_phase*xi) : env;
                src_A_s[i] = (mo.src_k_phase != 0) ? env*std::sin(mo.src_k_phase*xi) : 0.0;
            }
            for (int i = 0; i < N; ++i) {
                bool in = right ? (bool)rightB[i] : (bool)leftB[i];
                if (!in) continue;
                long double xi = right ? (xB[i]-a) : (-a-xB[i]);
                long double env = right ? std::exp(-(xB[i]-a)/skin_depth) : std::exp(-(-a-xB[i])/skin_depth);
                src_B_c[i] = (mo.src_k_phase != 0) ? env*std::cos(mo.src_k_phase*xi) : env;
                src_B_s[i] = (mo.src_k_phase != 0) ? env*std::sin(mo.src_k_phase*xi) : 0.0;
            }
        }
        // MODE: коэффициенты H. Hy: вне феррита mu=1; в феррите mu_yy_lin для моделей без
        // динамики My (JA/Preisach/Preisach2D/Linear) и sigma_m для Linear. Полунеявная схема
        //   mu (H^{n+1}-H^n)/dt = rot - 2 pi sigma_m (H^{n+1}+H^n) - 4 pi j_m.
        // Hz: Linear-феррит (mu_zz_lin, sigma_m); для остальных моделей Hz в феррите -- движки.
        Chy_a.assign(N, 1.0); Chy_b.assign(N, dt); Chz_a.assign(N, 1.0); Chz_b.assign(N, dt);
        mu_yy_B.assign(N, 1.0); mu_zz_B.assign(N, 1.0);
        const bool fer_has_My = (ferrite_model == LLG || ferrite_model == Hybrid);
        for (int i = 0; i < N; ++i) {
            if (!rightB[i]) continue;
            long double sm = sigma_m_lin;
            if (!fer_has_My) {
                long double mu = mo.mu_yy_lin;
                Chy_a[i] = (mu - 2*M_PI*sm*dt) / (mu + 2*M_PI*sm*dt);
                Chy_b[i] = dt / (mu + 2*M_PI*sm*dt);
                mu_yy_B[i] = mu;
            }
            if (ferrite_model == Linear) {
                long double mu = mo.mu_zz_lin;
                Chz_a[i] = (mu - 2*M_PI*sm*dt) / (mu + 2*M_PI*sm*dt);
                Chz_b[i] = dt / (mu + 2*M_PI*sm*dt);
                mu_zz_B[i] = mu;
            }
        }
        hy_custom = has_jmy || (!fer_has_My && (mo.mu_yy_lin != 1 || sigma_m_lin != 0));
        energy_weighted = (mo.eps_left != 1 || mo.eps_ferrite != 1 || (!fer_has_My && mo.mu_yy_lin != 1)
                           || (ferrite_model == Linear && mo.mu_zz_lin != 1));

        j_e_y_A.assign(N+1, 0.0); j_m_z_B.assign(N, 0.0);
        j_e_z_A.assign(N+1, 0.0); j_m_y_B.assign(N, 0.0);
        Ey_new.assign(N+1, 0.0); Ez_new.assign(N+1, 0.0); rotE_z.assign(N, 0.0);
        Hz_new.assign(N, 0.0); Hy_new.assign(N, 0.0);
        p_cell.assign(n_fer, 0.0); pnum_cell.assign(n_fer, 0.0);
        if (n_threads > 1) pool.reset(new ParallelPool(n_threads));
        setup_waveform();   // WAVE/PULSE (проверка параметров, нормировка формы)
        gap_setup();        // GAP (на динамику не влияет)
        reset_state();
    }

    // ------------------------------------------------------------------------
    // WAVE: форма сигнала источника.
    //   w(phi) = wf_scale * raw(u),  u = phi/(2 pi) mod 1,  rev: u -> (-u) mod 1  (w(-phi)).
    //   sine:        raw = sin(2 pi u)
    //   saw:         raw = 2 u_c (u_c = u в [-1/2, 1/2)), сброс +1 -> -1 у u_c = +-1/2 сглажен на ширине
    //                e = src_edge нечётным кубическим сплайном p(v) = (e - 3/2) v + v^3/2, v in [-1, 1]
    //                (непрерывны значение и наклон 2). raw(-u) = -raw(u) -- форма нечётна.
    //   saw_rev:     saw с обращением времени: w_rev(phi) = w_saw(-phi) (точно, тем же кодом).
    //   square_asym: уровни +(1-d) на доле d периода и -d на остальной (среднее 0), фронты --
    //                приподнятый косинус ширины e (антисимметричен -> среднее остаётся 0).
    //   harm2:       raw = sin(2 pi u) + h2 sin(4 pi u + psi) -- для psi != 0, pi/2 ... обращение
    //                времени НЕ сводится к сдвигу/смене знака (в отличие от saw, см. README §12.3).
    //   Нормировка: NORM_RMS -> rms(w) = 1/sqrt(2) (как у sin при той же amp); NORM_PEAK -> max|w| = 1.
    // ------------------------------------------------------------------------
    static inline long double smooth_step(long double x) {   // 0 -> 1 на [0,1], S(x) + S(1-x) = 1
        if (x <= 0) return 0.0;
        if (x >= 1) return 1.0;
        return 0.5L - 0.5L * std::cos((long double)M_PI * x);
    }
    long double src_wave_raw(long double u) const {
        const long double e = mo.src_edge;
        switch (mo.src_waveform) {
        case WF_SAW: case WF_SAW_REV: {
            const long double uc = u - std::floor(u + 0.5L);
            const long double hh = 0.5L - 0.5L * e;
            if (!(e > 0) || std::fabs(uc) <= hh) return 2 * uc;
            const long double v = (uc > 0) ? (uc - 0.5L) / (0.5L * e) : (uc + 0.5L) / (0.5L * e);
            return (e - 1.5L) * v + 0.5L * v * v * v;
        }
        case WF_SQUARE_ASYM: {
            const long double d = mo.src_duty, A = 1 - d, B = d;
            const long double u0 = u - std::floor(u + 0.5L);               // до фронта роста (u = 0)
            const long double u1 = (u - d) - std::floor(u - d + 0.5L);     // до фронта спада (u = d)
            long double on;
            if (e > 0 && std::fabs(u0) < 0.5L * e) on = smooth_step((u0 + 0.5L * e) / e);
            else if (e > 0 && std::fabs(u1) < 0.5L * e) on = 1 - smooth_step((u1 + 0.5L * e) / e);
            else on = (u < d) ? 1.0L : 0.0L;
            return -B + (A + B) * on;
        }
        case WF_HARM2:
            return std::sin(2 * (long double)M_PI * u) + mo.src_h2 * std::sin(4 * (long double)M_PI * u + mo.src_h2_phase);
        default:
            return std::sin(2 * (long double)M_PI * u);
        }
    }
    long double src_wave(long double phi) const {
        long double u = phi / (2 * (long double)M_PI); u -= std::floor(u);
        const bool rev = (mo.src_time_reverse != 0) != (mo.src_waveform == WF_SAW_REV);
        if (rev) { u = -u; u -= std::floor(u); }
        return wf_scale * src_wave_raw(u);
    }
    // PULSE: огибающая: в каждом цикле длины (on+off)*T -- накачка на [0, on*T) с гладкими фронтами
    // S(tau/Te)*S((on*T - tau)/Te), Te = min(src_pulse_edge*T, on*T/2); после src_cycles циклов -- 0.
    long double pulse_envelope(long double t_, long double T) const {
        const long double Ton = mo.src_on_periods * T, Tc = (mo.src_on_periods + mo.src_off_periods) * T;
        const long double c = std::floor(t_ / Tc);
        if (c < 0 || c >= (long double)mo.src_cycles) return 0.0;
        const long double tau = t_ - c * Tc;
        if (tau >= Ton) return 0.0;
        const long double Te = std::min(mo.src_pulse_edge * T, (long double)0.5 * Ton);
        return smooth_step(tau / Te) * smooth_step((Ton - tau) / Te);
    }
    void setup_waveform() {
        if (mo.src_waveform < WF_SINE || mo.src_waveform > WF_HARM2) throw std::invalid_argument("неизвестный src_waveform");
        if (mo.src_norm != NORM_RMS && mo.src_norm != NORM_PEAK) throw std::invalid_argument("неизвестный src_norm");
        if (!(mo.src_edge >= 0) || !(mo.src_edge < 0.5)) throw std::invalid_argument("src_edge должна быть в [0, 0.5)");
        if (mo.src_waveform == WF_SQUARE_ASYM) {
            if (!(mo.src_duty > 0) || !(mo.src_duty < 1)) throw std::invalid_argument("src_duty должна быть в (0, 1)");
            if (!(mo.src_edge < std::min(mo.src_duty, 1 - mo.src_duty)))
                throw std::invalid_argument("square_asym: src_edge должна быть < min(src_duty, 1 - src_duty)");
        }
        if (mo.src_cycles < 0) throw std::invalid_argument("src_cycles должно быть >= 0");
        if (mo.src_cycles > 0 && (!(mo.src_on_periods > 0) || !(mo.src_off_periods >= 0) || !(mo.src_pulse_edge > 0)))
            throw std::invalid_argument("PULSE: нужно src_on_periods > 0, src_off_periods >= 0, src_pulse_edge > 0");
        if (mo.src_k_phase != 0 && (mo.src_waveform != WF_SINE || mo.src_time_reverse != 0))
            throw std::invalid_argument("src_waveform != sine (или src_time_reverse) пока не совместимы с src_k_phase != 0");
        wf_custom = (mo.src_waveform != WF_SINE) || (mo.src_time_reverse != 0) || (mo.src_cycles > 0);
        wf_scale = 1.0;
        const int M = 1 << 16;
        auto stats = [&](long double& rms, long double& peak, long double& mean) {
            long double s2 = 0, mx = 0, sm = 0;
            for (int k = 0; k < M; ++k) {
                const long double w = src_wave_raw((k + 0.5L) / M);
                s2 += w * w; sm += w; mx = std::max(mx, (long double)std::fabs(w));
            }
            rms = std::sqrt(s2 / M); peak = mx; mean = sm / M;
        };
        long double rms = 1 / std::sqrt((long double)2), peak = 1, mean = 0;   // sin: без выборки (скан создаёт сотни sim)
        if (mo.src_waveform != WF_SINE) {
            stats(rms, peak, mean);
            if (!(peak > 0) || !(rms > 0)) throw std::invalid_argument("src_waveform: нулевая форма");
            wf_scale = (mo.src_norm == NORM_PEAK) ? 1 / peak : (1 / std::sqrt((long double)2)) / rms;
        }
        wf_rms = wf_scale * rms; wf_peak = wf_scale * peak; wf_mean = wf_scale * mean;
    }

    // ------------------------------------------------------------------------
    // GAP: точное дискретное тождество импульса в вакуумном зазоре (README §12.1--12.2).
    // В вакууме схема (c = 1, lam = dt/dx; TE, TM -- аналогично со знаками ниже)
    //   E_i^{n+1} = E_i^n - lam (H_{i+1/2}^{n+1/2} - H_{i-1/2}^{n+1/2}),
    //   H_{i+1/2}^{n+3/2} = H_{i+1/2}^{n+1/2} - lam (E_{i+1}^{n+1} - E_i^{n+1})
    // сохраняет ТОЧНО (алгебраически, до округления) величину
    //   G^n = dx/(4 pi) * sum_{k=iL}^{iR-1} [ Hz_{k+1/2}^{n+1/2} (Ey_k^n + Ey_{k+1}^n)
    //                                       - Hy_{k+1/2}^{n+1/2} (Ez_k^n + Ez_{k+1}^n) ] / 2
    // с потоком через узел i (интервал шага n -> n+1)
    //   T^Y_i = [ (Ey_i^{n+1})^2 + (Ez_i^{n+1})^2 + Hz_{i-1/2}^{n+1/2} Hz_{i+1/2}^{n+1/2}
    //                                             + Hy_{i-1/2}^{n+1/2} Hy_{i+1/2}^{n+1/2} ] / (8 pi):
    //   G^{n+1} - G^n = -dt (T^Y_iR - T^Y_iL).
    // В коде после шага E хранит E^{n+1}, H -- H^{n+3/2}, а *_new (после swap) -- H^{n+1/2}:
    // gap_momentum() = G по текущему состоянию, gap_flux(i) = T^Y_i за только что сделанный шаг.
    // Требование: все E-узлы [iL, iR] и H-узлы [iL, iR-1] -- вакуум (Ca = 1, Cb = lam, без источника).
    // Если узел iL_A / iR_A (ближайший к -a / +a) попал в стенку, граница сдвигается внутрь.
    // ------------------------------------------------------------------------
    void gap_setup() {
        auto vacE = [&](int i) {
            return i >= 1 && i <= N - 1 && !leftA[i] && !rightA[i] && sigma_e_profile[i] == 0 && eps_A[i] == 1
                   && Ca_e[i] == 1 && src_A_c[i] == 0 && src_A_s[i] == 0;
        };
        auto vacH = [&](int k) {
            return k >= 0 && k < N && !leftB[k] && !rightB[k] && src_B_c[k] == 0 && src_B_s[k] == 0
                   && Chy_a[k] == 1 && Chy_b[k] == dt && Chz_a[k] == 1 && Chz_b[k] == dt;
        };
        gap_iL = iL_A; gap_iR = iR_A;
        while (gap_iL < gap_iR && !vacE(gap_iL)) ++gap_iL;
        while (gap_iR > gap_iL && !vacE(gap_iR)) --gap_iR;
        gap_exact = gap_iR > gap_iL;
        for (int i = gap_iL; gap_exact && i <= gap_iR; ++i) gap_exact = vacE(i);
        for (int k = gap_iL; gap_exact && k < gap_iR; ++k) gap_exact = vacH(k);
    }
    long double gap_momentum() const {
        long double G = 0.0;
        for (int k = gap_iL; k < gap_iR; ++k)
            G += Hz[k] * (Ey[k] + Ey[k+1]) - Hy[k] * (Ez[k] + Ez[k+1]);
        return G * 0.5L * dx / (4 * M_PI);
    }
    long double gap_flux(int i) const {
        return (Ey[i]*Ey[i] + Ez[i]*Ez[i] + Hz_new[i-1]*Hz_new[i] + Hy_new[i-1]*Hy_new[i]) / (8 * M_PI);
    }
    GapPointFields gap_point(int i, int side) const {
        GapPointFields q;
        q.side = side; q.x = xA[i]; q.t = t; q.dt = dt;
        q.Ey = Ey[i]; q.Ez = Ez[i];
        q.Hy = 0.25L * (Hy[i-1] + Hy[i] + Hy_new[i-1] + Hy_new[i]);
        q.Hz = 0.25L * (Hz[i-1] + Hz[i] + Hz_new[i-1] + Hz_new[i]);
        q.dEy_dt = (Ey[i] - Ey_new[i]) / dt;
        q.dEz_dt = (Ez[i] - Ez_new[i]) / dt;
        q.dHy_dt = 0.5L * ((Hy[i-1] + Hy[i]) - (Hy_new[i-1] + Hy_new[i])) / dt;
        q.dHz_dt = 0.5L * ((Hz[i-1] + Hz[i]) - (Hz_new[i-1] + Hz_new[i])) / dt;
        return q;
    }
    // GAP: Delta T_xx в граничном узле (хук extra_stress_xx)
    long double gap_extra_T(int i, int side, int tc) const {
        return (tc == TC_NONE) ? 0.0L : extra_stress_xx(gap_point(i, side), tc);
    }
    // GAP: int Delta g_x dx по зазору (трапеции по E-узлам; хук extra_momentum_x)
    long double gap_extra_momentum(int tc) const {
        if (tc == TC_NONE) return 0.0;
        long double G = 0.0;
        for (int i = gap_iL; i <= gap_iR; ++i) {
            const long double w = (i == gap_iL || i == gap_iR) ? 0.5L : 1.0L;
            G += w * extra_momentum_x(gap_point(i, 0), tc);
        }
        return G * dx;
    }

    // MODE: выбор активной пары компонент (бывший TODO в reset_state).
    //   POL_AUTO: пара, которую возбуждает excitation_mode (je_y/jm_z -> TE, je_z/jm_y -> TM);
    //   LLG/Hybrid: ВСЕГДА обе пары -- намагниченность M (Rodrigues + Гильберт) связывает Hy и Hz
    //   (гиротропия mu_yz, mu_zy; при bias x связь линейная, при bias y/z -- через нелинейность),
    //   поэтому выключать вторую пару нельзя; при явном TE/TM печатается предупреждение.
    //   JA/Preisach/Preisach2D/Linear действуют только на Hz (скалярная модель по z), Hy в
    //   феррите линеен (mu_yy_lin) -> пары независимы, неактивная пара тождественно 0, её
    //   обновление пропускается (экономия ~половины операций с полями; для TM и JA/Preisach
    //   пропускается и весь (дорогой) неявный шаг феррита -- он действует только на Hz).
    void configure_polarization() {
        const int pol_exc = exc_polarization(excitation_mode);
        int pol = (mo.polarization == POL_AUTO) ? pol_exc : mo.polarization;
        mode_note.clear();
        const bool gyro = (ferrite_model == LLG || ferrite_model == Hybrid);
        if (gyro && pol != POL_BOTH) {
            if (mo.polarization != POL_AUTO)
                mode_note += "ВНИМАНИЕ: ferrite_model=LLG/Hybrid связывает Hy и Hz через M -> обновляются обе пары "
                             "(TE и TM), запрошенная поляризация проигнорирована. ";
            else
                mode_note += "LLG/Hybrid: гиротропный феррит связывает TE и TM -> обновляются обе пары. ";
            pol = POL_BOTH;
        }
        if (pol != POL_BOTH && pol != pol_exc)
            mode_note += "ВНИМАНИЕ: polarization не совпадает с парой, которую возбуждает excitation_mode -> "
                         "источник не действует (поля останутся нулевыми). ";
        if (ferrite_model == Linear && mo.mu_zz_lin < 1)
            mode_note += "ВНИМАНИЕ: mu_zz_lin < 1 -> проверьте условие Куранта (dt_frac). ";
        if (mo.mu_yy_lin < 1 && ferrite_model != LLG && ferrite_model != Hybrid)
            mode_note += "ВНИМАНИЕ: mu_yy_lin < 1 -> проверьте условие Куранта (dt_frac). ";
        if (gyro && mo.mu_yy_lin != 1)
            mode_note += "mu_yy_lin игнорируется для LLG/Hybrid (Hy в феррите через dMy/dt). ";
        if (!gyro && ferrite_model != Linear && upd_TM_would(pol))
            mode_note += "JA/Preisach действуют только на Hz: Hy в феррите линеен с mu_yy_lin. ";
        polarization = pol;
        upd_TE = (pol == POL_TE || pol == POL_BOTH);
        upd_TM = (pol == POL_TM || pol == POL_BOTH);
    }
    static bool upd_TM_would(int pol) { return pol == POL_TM || pol == POL_BOTH; }

    void reset_state() {
        // MODE: (был TODO «switch TE or TM depending on excitation_mode») -- активная пара
        // выбирается в configure_polarization(); все 4 массива по-прежнему выделены и обнулены
        // (их читают диагностика Txx/энергия и формат чекпойнта, который не менялся), но
        // step_once обновляет только активную пару: неактивная остаётся тождественно нулевой.
        configure_polarization();
        Ey.assign(N+1, 0.0); Ez.assign(N+1, 0.0); Hy.assign(N, 0.0); Hz.assign(N, 0.0); t = 0.0;
        // MODE: буферы *_new тоже обнуляются: после swap они хранят поле предыдущего полушага
        // (используется для центрирования H по времени при экспорте снимков).
        Ey_new.assign(N+1, 0.0); Ez_new.assign(N+1, 0.0); Hy_new.assign(N, 0.0); Hz_new.assign(N, 0.0);
        j_e_y_A.assign(N+1, 0.0); j_e_z_A.assign(N+1, 0.0); j_m_y_B.assign(N, 0.0); j_m_z_B.assign(N, 0.0);
        p_mag_dynamics = 0.0; p_num_residual = 0.0;
        if (ferrite_model == JA) { M_irr.assign(n_fer, 0.0); M_field.assign(n_fer, 0.0); }
        else if (ferrite_model == LLG) { Vec3 M0 = llg->initial_M(); M_llg.assign(n_fer, M0); }
        else if (ferrite_model == Hybrid) {
            hyb_M_irr.assign(n_fer, 0.0); hyb_M_field.assign(n_fer, 0.0);
            Vec3 M0 = llg->initial_M(); hyb_M.assign(n_fer, M0);
            last_HzJA.assign(n_fer, 0.0);
        }
        else if (ferrite_model == Preisach) {
            pr_state.assign(n_fer, std::vector<int8_t>(pr->n_hyst, -1));
            pr_M.assign(n_fer, -pr->Ms);
            if (mo.preisach_solver == 1) {   // FIX-HC: exact -- дробное состояние, согласованное начальное (alpha <= 0 -> +1)
                pr_state.clear();
                pr_sx.assign(n_fer, std::vector<double>(pr->n_hyst, -1.0));
                for (int fi = 0; fi < n_fer; ++fi) { pr->init_exact(pr_sx[fi].data()); pr_M[fi] = pr->M_of(pr_sx[fi].data()); }
            }
        }
        else if (ferrite_model == Preisach2D) {
            // FIX: было pr_state.assign(n_fer, std::vector<int8_t>(n_pairs, -1)) --
            // n_fer*n_grid^2 байт. Бит 0 == состояние -1 (начальное), бит 1 == +1.
            if (pr2d_algo == PR2D_BITS)
                pr2d_bits.assign(n_fer, std::vector<uint64_t>(PreisachEngine2D::bit_words(pr2d->n_pairs), 0ULL));
            else
                pr2d_rows.assign(n_fer, std::vector<int32_t>(pr2d->n_grid, 0));
            pr_M.assign(n_fer, -pr2d->Ms);
            if (mo.preisach_solver == 1) {   // FIX-HC2: exact -- дробные доли, согласованное начальное (alpha <= 0 -> +1)
                pr2d_fr.assign(n_fer, std::vector<double>(pr2d->n_grid, 0.0));
                for (int fi = 0; fi < n_fer; ++fi) {
                    if (pr2d_algo == PR2D_BITS) {
                        pr2d->init_exact(pr2d_bits[fi].data(), pr2d_fr[fi].data());
                        pr_M[fi] = pr2d->M_exact_bits(pr2d_bits[fi].data(), pr2d_fr[fi].data());
                    } else {
                        pr2d->init_exact(pr2d_rows[fi].data(), pr2d_fr[fi].data());
                        pr_M[fi] = pr2d->M_exact(pr2d_rows[fi].data(), pr2d_fr[fi].data());
                    }
                }
            }
        }
    }

    // Память под состояние ферритовой модели (байт) -- для печати оценки.
    double state_bytes() const {
        if (ferrite_model == Preisach) return (double)n_fer * pr->n_hyst * (mo.preisach_solver == 1 ? 8.0 : 1.0);   // FIX-HC
        if (ferrite_model == Preisach2D) {
            const double fx = (mo.preisach_solver == 1) ? (double)n_fer * 8.0 * pr2d->n_grid : 0.0;   // FIX-HC2
            if (pr2d_algo == PR2D_BITS) return (double)n_fer * 8.0 * PreisachEngine2D::bit_words(pr2d->n_pairs) + fx;
            return (double)n_fer * 4.0 * pr2d->n_grid + fx;
        }
        return (double)n_fer * 9.0 * sizeof(long double);
    }

    long double Txx_at(int iA) const {
        long double Hy_A = (iA > 0 && iA < N) ? 0.5*(Hy[iA-1]+Hy[iA]) : 0.0;
        long double Hz_A = (iA > 0 && iA < N) ? 0.5*(Hz[iA-1]+Hz[iA]) : 0.0;
        return (Ey[iA]*Ey[iA] + Ez[iA]*Ez[iA] + Hy_A*Hy_A + Hz_A*Hz_A) / (8*M_PI);
    }

    // PERF: параллельный (или последовательный) обход ячеек феррита.
    template <class F>
    void for_each_fer(F&& f) {
#ifdef USE_OPENMP
        if (n_threads > 1) {
            #pragma omp parallel for schedule(static) num_threads(n_threads)
            for (int fi = 0; fi < n_fer; ++fi) f(fi);
            return;
        }
#endif
        if (pool && n_threads > 1) { std::function<void(int)> fn = f; pool->parallel_for(n_fer, fn); }
        else { for (int fi = 0; fi < n_fer; ++fi) f(fi); }
    }

    long double step_once(long double omega0, long double amp, long double ramp_periods, long double T) {
        long double ramp = std::min((long double)1.0, t / (ramp_periods * T));
        // RAMP: гладкое включение cos^2 (ramp_shape=1): S(t/(K T)) = (1 - cos(pi t/(K T)))/2, S' = 0 на концах;
        // по умолчанию (ramp_shape=0) -- прежний линейный разгон бит-в-бит.
        if (mo.ramp_shape == 1) ramp = smooth_step(t / (ramp_periods * T));
        // WAVE/PULSE: по умолчанию (wf_custom = false) -- прежняя формула (бит-в-бит). В импульсном
        // режиме огибающая pulse_envelope заменяет ramp (ramp_periods не используется).
        if (wf_custom && mo.src_cycles > 0) ramp = pulse_envelope(t, T);
        long double s = wf_custom ? amp * ramp * src_wave(omega0 * t) : amp * ramp * std::sin(omega0 * t);
        // MODE: источник пишется только в «свой» массив тока (остальные три тождественно 0 с
        // reset_state). Каждый шаг активный массив перезаписывается ЦЕЛИКОМ (вне стенки
        // огибающая = 0), поэтому прежнее std::fill не нужно (PERF; значения те же).
        // При src_k_phase = 0 -- в точности прежняя формула j = s*src (бит-в-бит).
        {
            std::vector<long double>& jt = has_jmz ? j_m_z_B : has_jmy ? j_m_y_B : has_jez ? j_e_z_A : j_e_y_A;
            const std::vector<long double>& sc = exc_is_magnetic(excitation_mode) ? src_B_c : src_A_c;
            const std::vector<long double>& ss = exc_is_magnetic(excitation_mode) ? src_B_s : src_A_s;
            const int nj = (int)jt.size();
            if (mo.src_k_phase == 0) { for (int i = 0; i < nj; ++i) jt[i] = s * sc[i]; }
            else {
                const long double sa = amp * ramp, sw = std::sin(omega0 * t), cw = std::cos(omega0 * t);
                for (int i = 0; i < nj; ++i) jt[i] = sa * (sw * sc[i] - cw * ss[i]);   // sin(w t - k xi)*env
            }
        }

        long double P_e = 0.0;
        // MODE: обновляется только активная пара. Формулы для Ey и Ez (без je_z) -- исходные.
        if (upd_TE) {
            for (int i = 1; i < N; ++i)
                Ey_new[i] = Ca_e[i]*Ey[i] - Cb_e[i]*(Hz[i]-Hz[i-1])
                          - (mo.src_sigma_fix ? Cj_e[i]*j_e_y_A[i] : dt*4*M_PI*j_e_y_A[i]);
            Ey_new[0] = Ey_new[N] = 0.0;
            if (has_jey) for (int i = 0; i <= N; ++i) P_e -= j_e_y_A[i] * 0.5*(Ey[i]+Ey_new[i]) * dx;
            Ey.swap(Ey_new);   // PERF: вместо копирования Ey = Ey_new
        }
        if (upd_TM) {
            if (has_jez) {   // MODE: dEz/dt = dHy/dx - 4 pi je_z
                for (int i = 1; i < N; ++i)
                    Ez_new[i] = Ca_e[i]*Ez[i] + Cb_e[i]*(Hy[i]-Hy[i-1]) - Cj_e[i]*j_e_z_A[i];
            } else {
                for (int i = 1; i < N; ++i) Ez_new[i] = Ca_e[i]*Ez[i] + Cb_e[i]*(Hy[i]-Hy[i-1]);
            }
            Ez_new[0] = Ez_new[N] = 0.0;
            if (has_jez) for (int i = 0; i <= N; ++i) P_e -= j_e_z_A[i] * 0.5*(Ez[i]+Ez_new[i]) * dx;
            Ez.swap(Ez_new);
        }

        if (upd_TE) for (int i = 0; i < N; ++i) rotE_z[i] = (Ey[i+1]-Ey[i]) / dx;

        if (upd_TM) {
            std::fill(Hy_new.begin(), Hy_new.end(), (long double)0.0);
            if (!hy_custom) { for (int i = 0; i < N; ++i) Hy_new[i] = Hy[i] + (dt/dx)*(Ez[i+1]-Ez[i]); }
            else {   // MODE: mu dHy/dt = dEz/dx - 4 pi sigma_m Hy - 4 pi jm_y
                for (int i = 0; i < N; ++i)
                    Hy_new[i] = Chy_a[i]*Hy[i] + Chy_b[i]*((Ez[i+1]-Ez[i])/dx - 4*M_PI*j_m_y_B[i]);
            }
        }
        if (upd_TE) {
            std::fill(Hz_new.begin(), Hz_new.end(), (long double)0.0);
            for (int i = 0; i < N; ++i) { if (!rightB[i]) Hz_new[i] = Hz[i] - dt*rotE_z[i] - dt*4*M_PI*j_m_z_B[i]; }
        }

        if (!upd_TE && ferrite_model != LLG && ferrite_model != Hybrid) {
            // MODE: TM без гиротропии: скалярные модели (JA/Preisach/Linear) действуют только на Hz,
            // который тождественно 0 -> неявный шаг феррита пропускается целиком.
            p_mag_dynamics = 0.0; p_num_residual = 0.0;
        } else if (ferrite_model == Linear) {
            // MODE: линейный феррит, mu_zz dHz/dt = -dEy/dx - 4 pi sigma_m Hz - 4 pi jm_z
            for (int fi = 0; fi < n_fer; ++fi) {
                int i = fer_cells[fi];
                Hz_new[i] = Chz_a[i]*Hz[i] - Chz_b[i]*(rotE_z[i] + 4*M_PI*j_m_z_B[i]);
            }
            p_mag_dynamics = 0.0; p_num_residual = 0.0;
        } else if (ferrite_model == JA) {
            const long double leak_coef = 4*M_PI*ja->sigma_m_leak*dt;  // DIAG (тот же leak, что в newton_branch)
            for_each_fer([&](int fi) {
                int i = fer_cells[fi];
                long double rhs_extra = dt*rotE_z[i] + dt*4*M_PI*j_m_z_B[i];
                long double Hz_f, M_irr_new, M_new;
                ja->implicit_step(M_irr[fi], Hz[i], M_field[fi], rhs_extra, dt, n_newton, 0.25, 1e-5, Hz_f, M_irr_new, M_new);
                p_cell[fi] = 0.5*(Hz[i]+Hz_f) * (M_new-M_field[fi]) / dt * dx;
                // DIAG: невязка дискретного закона Фарадея после неявного шага
                long double F_res = Hz_f - Hz[i] + 4*M_PI*(M_new - M_field[fi]) + leak_coef*Hz_f + rhs_extra;
                pnum_cell[fi] = 0.5*(Hz[i]+Hz_f) * F_res / (4*M_PI*dt) * dx;
                Hz_new[i] = Hz_f; M_irr[fi] = M_irr_new; M_field[fi] = M_new;
            });
            long double p_mag_acc = 0.0, p_num_acc = 0.0;
            for (int fi = 0; fi < n_fer; ++fi) { p_mag_acc += p_cell[fi]; p_num_acc += pnum_cell[fi]; }
            p_mag_dynamics = p_mag_acc; p_num_residual = p_num_acc;
        } else if (ferrite_model == LLG) {
            int fi = 0;
            long double p_mag_acc = 0.0;
            for (int i = 0; i < N; ++i) {
                if (!rightB[i]) continue;
                Vec3 M_new; long double dMy_dt, dMz_dt;
                llg->step(M_llg[fi], Hy[i], Hz[i], dt, M_new, dMy_dt, dMz_dt);
                p_mag_acc += (Hy[i]*dMy_dt + Hz[i]*dMz_dt) * dx;
                M_llg[fi] = M_new;
                Hy_new[i] = Hy[i] + (dt/dx)*(Ez[i+1]-Ez[i]) - dt*4*M_PI*dMy_dt;
                if (has_jmy) Hy_new[i] -= dt*4*M_PI*j_m_y_B[i];   // MODE: jm_y в ферритовой стенке
                Hz_new[i] = Hz[i] - dt*rotE_z[i] - dt*4*M_PI*j_m_z_B[i] - dt*4*M_PI*dMz_dt;
                fi++;
            }
            p_mag_dynamics = p_mag_acc; p_num_residual = 0.0;
        } else if (ferrite_model == Hybrid) {
            int fi = 0;
            long double p_mag_acc = 0.0;
            for (int i = 0; i < N; ++i) {
                if (!rightB[i]) continue;
                long double rhs_extra_z = dt*rotE_z[i] + dt*4*M_PI*j_m_z_B[i];
                long double Hz_after_JA, M_irr_new, M_field_new;
                ja->implicit_step(hyb_M_irr[fi], Hz[i], hyb_M_field[fi], rhs_extra_z, dt, n_newton, 0.25, 1e-5, Hz_after_JA, M_irr_new, M_field_new);
                p_mag_acc += 0.5*(Hz[i]+Hz_after_JA) * (M_field_new-hyb_M_field[fi]) / dt * dx;
                hyb_M_irr[fi] = M_irr_new; hyb_M_field[fi] = M_field_new;
                last_HzJA[fi] = Hz_after_JA;
                Vec3 M_new; long double dMy_dt, dMz_dt;
                llg->step(hyb_M[fi], Hy[i], Hz_after_JA, dt, M_new, dMy_dt, dMz_dt);
                p_mag_acc += (Hy[i]*dMy_dt + Hz_after_JA*dMz_dt) * dx;
                hyb_M[fi] = M_new;
                Hy_new[i] = Hy[i] + (dt/dx)*(Ez[i+1]-Ez[i]) - dt*4*M_PI*dMy_dt;
                if (has_jmy) Hy_new[i] -= dt*4*M_PI*j_m_y_B[i];   // MODE: jm_y в ферритовой стенке
                Hz_new[i] = Hz_after_JA - dt*4*M_PI*dMz_dt;
                fi++;
            }
            p_mag_dynamics = p_mag_acc; p_num_residual = 0.0;
        } else if (ferrite_model == Preisach || ferrite_model == Preisach2D) {
            const long double leak_coef = 4*M_PI*sigma_m_leak_pr*dt;
            for_each_fer([&](int fi) {
                int i = fer_cells[fi];
                long double rhs_extra = dt*rotE_z[i] + dt*4*M_PI*j_m_z_B[i];
                long double Hz_f, M_new;
                if (ferrite_model == Preisach && mo.preisach_solver == 1)   // FIX-HC: энергосогласованный шаг
                    pr->implicit_step_exact(pr_sx[fi].data(), Hz[i], pr_M[fi], rhs_extra, leak_coef, Hz_f, M_new);
                else if (ferrite_model == Preisach)
                    pr->implicit_step(pr_state[fi].data(), Hz[i], pr_M[fi], rhs_extra, leak_coef, n_newton, Hz_f, M_new);
                else if (mo.preisach_solver == 1 && pr2d_algo == PR2D_BITS)   // FIX-HC2: энергосогласованный шаг 2D
                    pr2d->implicit_step_exact(pr2d_bits[fi].data(), pr2d_fr[fi].data(), Hz[i], pr_M[fi], rhs_extra, leak_coef, Hz_f, M_new);
                else if (mo.preisach_solver == 1)                             // FIX-HC2
                    pr2d->implicit_step_exact(pr2d_rows[fi].data(), pr2d_fr[fi].data(), Hz[i], pr_M[fi], rhs_extra, leak_coef, Hz_f, M_new);
                else if (pr2d_algo == PR2D_BITS)
                    pr2d->implicit_step(pr2d_bits[fi].data(), Hz[i], pr_M[fi], rhs_extra, leak_coef, n_newton, Hz_f, M_new);
                else
                    pr2d->implicit_step(pr2d_rows[fi].data(), Hz[i], pr_M[fi], rhs_extra, leak_coef, n_newton, Hz_f, M_new);
                p_cell[fi] = 0.5*(Hz[i]+Hz_f) * (M_new-pr_M[fi]) / dt * dx;
                // DIAG: невязка F после фиксации состояния реле. Реальное приращение
                // B = H+4piM в ячейке равно (-rhs_extra - leak*H_new + F_res), т.е.
                // F_res действует как фиктивный магнитный ток -> мощность H*F_res/(4pi dt).
                long double F_res = Hz_f - Hz[i] + 4*M_PI*(M_new - pr_M[fi]) + leak_coef*Hz_f + rhs_extra;
                pnum_cell[fi] = 0.5*(Hz[i]+Hz_f) * F_res / (4*M_PI*dt) * dx;
                Hz_new[i] = Hz_f; pr_M[fi] = M_new;
            });
            long double p_mag_acc = 0.0, p_num_acc = 0.0;
            for (int fi = 0; fi < n_fer; ++fi) { p_mag_acc += p_cell[fi]; p_num_acc += pnum_cell[fi]; }
            p_mag_dynamics = p_mag_acc; p_num_residual = p_num_acc;
        }

        long double P_m = 0.0;
        if (has_jmz) for (int i = 0; i < N; ++i) P_m -= j_m_z_B[i] * 0.5*(Hz[i]+Hz_new[i]) * dx;
        if (has_jmy) for (int i = 0; i < N; ++i) P_m -= j_m_y_B[i] * 0.5*(Hy[i]+Hy_new[i]) * dx;   // MODE
        // MODE: swap только активных пар; после swap *_new хранит H предыдущего полушага.
        if (upd_TM) Hy.swap(Hy_new);
        if (upd_TE) Hz.swap(Hz_new);
        t += dt;   // PERF: вместо копирования
        // NOTE: возвращается МОЩНОСТЬ источника -j.E (или -j_m.H), проинтегрированная
        // по x (энергия / время / площадь). Множителя dt здесь нет -- см. mendrive_run.
        return P_e + P_m;
    }

    bool fields_finite() const { for (long double v : Hz) if (!std::isfinite(v)) return false; return true; }

    // Диагностика энергобаланса: прямой временной интеграл закона Джоуля
    // sigma_e*E^2 по обеим проводящим стенкам (профиль sigma_e_profile на
    // A-сетке) + sigma_m_leak*H^2 по ферритовой стенке (линейный вязкий
    // канал JA/Hybrid/Preisach) + H*dM/dt (энергия, передаваемая
    // намагниченности -- площадь петли гистерезиса для JA/Preisach/Hybrid,
    // работа демпфирования Гильберта для LLG).
    long double dissipated_power_density() const {
        long double p_diss = 0.0;
        for (int i = 0; i <= N; ++i) {
            p_diss += sigma_e_profile[i] * (Ey[i]*Ey[i] + Ez[i]*Ez[i]) * dx;
        }
        long double sigma_m_wall = 0.0;
        if (ferrite_model == JA || ferrite_model == Hybrid) sigma_m_wall = ja->sigma_m_leak;
        else if (ferrite_model == Preisach || ferrite_model == Preisach2D) sigma_m_wall = sigma_m_leak_pr;
        else if (ferrite_model == Linear) sigma_m_wall = sigma_m_lin;   // MODE
        if (sigma_m_wall != 0.0) {
            for (int i = 0; i < N; ++i) {
                if (!rightB[i]) continue;
                p_diss += sigma_m_wall * (Hy[i]*Hy[i] + Hz[i]*Hz[i]) * dx;
            }
        }
        p_diss += p_mag_dynamics;
        return p_diss;
    }

    // DIAG: те же три слагаемых по отдельности (для разбора баланса).
    void dissipated_power_parts(long double& p_e, long double& p_m_wall, long double& p_mag) const {
        p_e = 0.0;
        for (int i = 0; i <= N; ++i) p_e += sigma_e_profile[i] * (Ey[i]*Ey[i] + Ez[i]*Ez[i]) * dx;
        long double sigma_m_wall = 0.0;
        if (ferrite_model == JA || ferrite_model == Hybrid) sigma_m_wall = ja->sigma_m_leak;
        else if (ferrite_model == Preisach || ferrite_model == Preisach2D) sigma_m_wall = sigma_m_leak_pr;
        else if (ferrite_model == Linear) sigma_m_wall = sigma_m_lin;   // MODE
        p_m_wall = 0.0;
        if (sigma_m_wall != 0.0)
            for (int i = 0; i < N; ++i) if (rightB[i]) p_m_wall += sigma_m_wall * (Hy[i]*Hy[i] + Hz[i]*Hz[i]) * dx;
        p_mag = p_mag_dynamics;
    }

    // DIAG: полная энергия ЭМ поля (E^2+H^2)/(8 pi) на единицу площади.
    long double field_energy() const {
        long double W = 0.0;
        if (energy_weighted) {   // MODE: eps E^2 + mu H^2 при eps/mu стенок != 1
            for (int i = 0; i <= N; ++i) W += eps_A[i] * (Ey[i]*Ey[i] + Ez[i]*Ez[i]) * dx;
            for (int i = 0; i < N; ++i) W += (mu_yy_B[i]*Hy[i]*Hy[i] + mu_zz_B[i]*Hz[i]*Hz[i]) * dx;
            return W / (8*M_PI);
        }
        for (int i = 0; i <= N; ++i) W += (Ey[i]*Ey[i] + Ez[i]*Ez[i]) * dx;
        for (int i = 0; i < N; ++i) W += (Hy[i]*Hy[i] + Hz[i]*Hz[i]) * dx;
        return W / (8*M_PI);
    }

    // FIELDS: намагниченность на B-сетке (длина N, 0 вне феррита). Время -- как у H после шага
    // (t + dt/2). JA/Preisach/Preisach2D: скаляр вдоль z (действует на Hz) -> Mz;
    // LLG: вектор M; Hybrid: M_LLG + z-составляющая JA; Linear (и Hy при mu_yy_lin != 1):
    // M = (mu - 1) H / (4 pi), так что B = H + 4 pi M = mu H.
    void magnetization_B(std::vector<long double>& Mx, std::vector<long double>& My,
                         std::vector<long double>& Mz) const {
        Mx.assign(N, 0.0); My.assign(N, 0.0); Mz.assign(N, 0.0);
        for (int fi = 0; fi < n_fer; ++fi) {
            const int i = fer_cells[fi];
            if (ferrite_model == JA) Mz[i] = M_field[fi];
            else if (ferrite_model == Preisach || ferrite_model == Preisach2D) Mz[i] = pr_M[fi];
            else if (ferrite_model == LLG) { Mx[i] = M_llg[fi].x; My[i] = M_llg[fi].y; Mz[i] = M_llg[fi].z; }
            else if (ferrite_model == Hybrid) { Mx[i] = hyb_M[fi].x; My[i] = hyb_M[fi].y; Mz[i] = hyb_M[fi].z + hyb_M_field[fi]; }
            else if (ferrite_model == Linear) Mz[i] = (mu_zz_B[i] - 1) * Hz[i] / (4*M_PI);
            if (ferrite_model != LLG && ferrite_model != Hybrid) My[i] = (mu_yy_B[i] - 1) * Hy[i] / (4*M_PI);
        }
    }

    // ------------------------------------------------------------------------
    // USERFORCE: сила по объёмной формуле пользователя (32.1*), вариант Б, и точный дискретный баланс
    // импульса Минковского на сетке Йи (README §13.4; numpy-копия -- fdtd1d_ref.UserForceRef).
    // Дискретный импульс поля (TE; для TM -- со знаком минус на (Ez, Hy, My)):
    //   G^n = dx/(4 pi) sum_k B_k^{n+1/2} (D_k^n + D_{k+1}^n)/2,  D = eps E,  B = H + 4 pi M.
    // Схема даёт ТОЧНО (алгебраически, до округления) G^{n+1} - G^n = -dt * F^M, где F^M -- сумма вкладов
    // UFSide.je + jm + fe + fm + pec по ячейкам (с J и K, взятыми из дискретных законов Ампера и Фарадея:
    // J = sigma_e E + сторонний ток, K = sigma_m H + сторонний ток + невязка неявного шага). По областям
    // (левое тело -- H-ячейки [0, gap_iL), правое -- [gap_iR, N)):
    //   F^M_L = -T^Y(gap_iL) - dG_L/dt,   F^M_R = +T^Y(gap_iR) - dG_R/dt   (T^Y -- gap_flux).
    // Плотность пользователя (вариант Б) = F^M + f_dyn (знак при j_m x D задаётся в main.cpp).
    // Моменты времени: E^n = *_new (после swap), E^{n+1} = Ey/Ez, H^{n+1/2} = H*_new, H^{n+3/2} = Hy/Hz;
    // M^{n+1/2} -- uf_pre() до шага, M^{n+3/2} -- uf_post() после шага. На динамику не влияет.
    // ------------------------------------------------------------------------
    std::vector<long double> uf_Mx, uf_My0, uf_Mz0, uf_My1, uf_Mz1;
    int uf_fL = -1, uf_fR = -1;      // E-узлы граней x = -a (за последней ячейкой левой стенки) и x = +a
    int uf_jump_tensor = UFJ_EH;
    void uf_setup(int jump_tensor) {
        uf_jump_tensor = jump_tensor;
        uf_fL = (n_left > 0) ? n_left : -1;
        uf_fR = (n_fer > 0) ? fer_cells[0] : -1;
        if (uf_fR >= N) uf_fR = -1;
        uf_Mx.assign(N, 0.0); uf_My0.assign(N, 0.0); uf_Mz0.assign(N, 0.0);
        uf_My1.assign(N, 0.0); uf_Mz1.assign(N, 0.0);
    }
    // G_L, G_gap, G_R по текущему состоянию (E -- узлы A, H, M -- ячейки B одного момента схемы)
    void uf_momentum(const std::vector<long double>& My, const std::vector<long double>& Mz,
                     long double& GL, long double& Gg, long double& GR) const {
        const long double fp = 4 * M_PI;
        long double gl = 0, gg = 0, gr = 0;
        for (int k = 0; k < N; ++k) {
            long double g = 0;
            if (upd_TE) g += (Hz[k] + fp * Mz[k]) * 0.5L * (eps_A[k] * Ey[k] + eps_A[k+1] * Ey[k+1]);
            if (upd_TM) g -= (Hy[k] + fp * My[k]) * 0.5L * (eps_A[k] * Ez[k] + eps_A[k+1] * Ez[k+1]);
            if (k < gap_iL) gl += g; else if (k < gap_iR) gg += g; else gr += g;
        }
        const long double sc = dx / fp;
        GL = gl * sc; Gg = gg * sc; GR = gr * sc;
    }
    // до step_once: M^{n+1/2} и импульсы G^n
    void uf_pre(long double& GL, long double& Gg, long double& GR) {
        magnetization_B(uf_Mx, uf_My0, uf_Mz0);
        uf_momentum(uf_My0, uf_Mz0, GL, Gg, GR);
    }
    // -[Pi_xx] на грани: Pi(внутри) - Pi(вакуум) для i_face с ячейкой k_in тела (поле на грани -- E^{n+1}, H^{n+1/2}).
    long double uf_jump_at(const std::vector<long double>& E1, const std::vector<long double>& H1,
                           const std::vector<long double>& M1, int i_face, int k_in) const {
        if (uf_jump_tensor == UFJ_EH) return 0.0;   // касательные E, H непрерывны (1D, k = 0) -> [T^vac(E,H)] = 0
        const long double fp = 4 * M_PI, ep8 = 8 * M_PI;
        const long double Ef = E1[i_face], Hf = 0.5L * (H1[i_face - 1] + H1[i_face]);
        const long double ein = (k_in < i_face) ? eps_A[i_face - 1] : eps_A[i_face + 1];
        const long double Bin = Hf + fp * M1[k_in];
        if (uf_jump_tensor == UFJ_M) return (ein * Ef * Ef + Hf * Bin) / ep8 - (Ef * Ef + Hf * Hf) / ep8;
        return (Bin * Bin - Hf * Hf) / ep8;          // UFJ_EB: вакуумный тензор микроскопических E, B
    }
    // вклады одной поляризации; sp = +1 (TE), -1 (TM); c -- знак ротора: TE eps dE/dt = -dH/dx - 4 pi J (c = -1),
    // dB/dt = -dE/dx - 4 pi K; TM: c = +1.
    void uf_pol(const std::vector<long double>& E0, const std::vector<long double>& E1,
                const std::vector<long double>& H1, const std::vector<long double>& H2,
                const std::vector<long double>& M1, const std::vector<long double>& M2,
                long double sp, long double c, UFSide& L, UFSide& R) const {
        const long double fp = 4 * M_PI, ep8 = 8 * M_PI;
        const int iL = gap_iL, iR = gap_iR;
        // E-узлы: j_e x B, dP/dt x B (Bbar -- среднее B^{n+1/2} соседних ячеек; в граничных узлах зазора --
        // только половина со стороны тела) и mu-грань (M_{i-1} H_i - M_i H_{i-1})/2
        for (int i = 1; i < N; ++i) {
            const bool inL = (i <= iL), inR = (i >= iR);
            if (!inL && !inR) continue;
            const long double dE = E1[i] - E0[i];
            const long double J = (c * (H1[i] - H1[i-1]) / dx - eps_A[i] * dE / dt) / fp;
            const long double Pd = (eps_A[i] - 1) * dE / (fp * dt);
            const long double Ba = H1[i-1] + fp * M1[i-1], Bb = H1[i] + fp * M1[i];
            const long double Bbar = (i == iL) ? 0.5L * Ba : ((i == iR) ? 0.5L * Bb : 0.5L * (Ba + Bb));
            UFSide& S = inL ? L : R;
            S.je  += sp * J * Bbar * dx;
            S.dyn += sp * Pd * Bbar * dx;
            S.fm  += 0.5L * (M1[i-1] * H1[i] - M1[i] * H1[i-1]);
        }
        // ячейки B: -(j_m x D), -(dM/dt x D), eps-грань между E-узлами k, k+1
        for (int k = 0; k < N; ++k) {
            const bool inL = (k < iL), inR = (k >= iR);
            if (!inL && !inR) continue;
            const long double b1 = H1[k] + fp * M1[k], b2 = H2[k] + fp * M2[k];
            const long double K = (c * (E1[k+1] - E1[k]) / dx - (b2 - b1) / dt) / fp;
            const long double Md = (M2[k] - M1[k]) / dt;
            const long double Dbar = 0.5L * (eps_A[k] * E1[k] + eps_A[k+1] * E1[k+1]);
            UFSide& S = inL ? L : R;
            S.jm  += sp * K * Dbar * dx;
            S.dyn += sp * Md * Dbar * dx;
            S.fe  += -(eps_A[k+1] - eps_A[k]) * E1[k] * E1[k+1] / ep8;
        }
        // идеальные проводники x = x_min, x = x_max (E = 0): давление H B/(8 pi) крайних ячеек
        L.pec += -H1[0] * (H1[0] + fp * M1[0]) / ep8;
        R.pec +=  H1[N-1] * (H1[N-1] + fp * M1[N-1]) / ep8;
        // скачок тензора на гранях x = -a, x = +a (столбец F_jump_vac; в сумму -- только при user_force_include_jump=1)
        if (uf_fL >= 1 && uf_fL <= N - 1) L.jump += uf_jump_at(E1, H1, M1, uf_fL, uf_fL - 1);
        if (uf_fR >= 1 && uf_fR <= N - 1) R.jump -= uf_jump_at(E1, H1, M1, uf_fR, uf_fR);
    }
    // после step_once: вклады за шаг по областям и импульсы G^{n+1}
    void uf_post(UFSide& L, UFSide& R, long double& GL, long double& Gg, long double& GR) {
        magnetization_B(uf_Mx, uf_My1, uf_Mz1);
        L = UFSide(); R = UFSide();
        if (upd_TE) uf_pol(Ey_new, Ey, Hz_new, Hz, uf_Mz0, uf_Mz1, +1.0L, -1.0L, L, R);
        if (upd_TM) uf_pol(Ez_new, Ez, Hy_new, Hy, uf_My0, uf_My1, -1.0L, +1.0L, L, R);
        uf_momentum(uf_My1, uf_Mz1, GL, Gg, GR);
    }

    // MODE: краткое описание выбранного режима (печать в main.cpp и через C API).
    std::string mode_info() const {
        static const char* exc_names[EXC_COUNT] = {"jm_z_right (magnetic_right)", "je_y_left (electric_left)",
            "je_z_left", "jm_y_right", "je_y_right", "je_z_right", "jm_z_left", "jm_y_left"};
        static const char* pol_names[4] = {"auto", "TE", "TM", "both"};
        std::string sres = std::string("excitation=") + exc_names[excitation_mode] + " ("
            + (exc_polarization(excitation_mode) == POL_TE ? "TE: Ey,Hz" : "TM: Ez,Hy") + "), polarization="
            + pol_names[polarization] + " (обновляются: " + (upd_TE ? "Ey,Hz " : "") + (upd_TM ? "Ez,Hy" : "") + ")";
        if (!mode_note.empty()) sres += "; " + mode_note;
        return sres;
    }

    // Глобальный индекс B-ячейки пробы (fi-я ячейка феррита) или -1.
    int probe_global_index(int probe_idx) const {
        return (probe_idx >= 0 && probe_idx < n_fer) ? fer_cells[probe_idx] : -1;
    }

    // ---------------- чекпойнт: полное динамическое состояние ----------------
    bool save_state(FILE* f) const {
        const uint32_t magic = 0x4D445354; // 'MDST'
        uint32_t ld = sizeof(long double);
        bool ok = ck_write_pod(f, magic) && ck_write_pod(f, ld) && ck_write_pod(f, ferrite_model)
               && ck_write_pod(f, pr2d_algo) && ck_write_pod(f, N) && ck_write_pod(f, n_fer)
               && ck_write_pod(f, t) && ck_write_pod(f, p_mag_dynamics) && ck_write_pod(f, p_num_residual)
               && ck_write_vec(f, Ey) && ck_write_vec(f, Ez) && ck_write_vec(f, Hy) && ck_write_vec(f, Hz);
        if (!ok) return false;
        if (ferrite_model == JA) ok = ck_write_vec(f, M_irr) && ck_write_vec(f, M_field);
        else if (ferrite_model == LLG) ok = ck_write_vec(f, M_llg);
        else if (ferrite_model == Hybrid)
            ok = ck_write_vec(f, hyb_M_irr) && ck_write_vec(f, hyb_M_field) && ck_write_vec(f, hyb_M) && ck_write_vec(f, last_HzJA);
        else if (ferrite_model == Preisach) {
            ok = ck_write_vec(f, pr_M);
            for (int fi = 0; ok && fi < n_fer; ++fi)
                ok = (mo.preisach_solver == 1) ? ck_write_vec(f, pr_sx[fi]) : ck_write_vec(f, pr_state[fi]);   // FIX-HC
        } else if (ferrite_model == Preisach2D) {
            ok = ck_write_vec(f, pr_M);
            for (int fi = 0; ok && fi < n_fer; ++fi)
                ok = (pr2d_algo == PR2D_BITS) ? ck_write_vec(f, pr2d_bits[fi]) : ck_write_vec(f, pr2d_rows[fi]);
            for (int fi = 0; ok && mo.preisach_solver == 1 && fi < n_fer; ++fi) ok = ck_write_vec(f, pr2d_fr[fi]);   // FIX-HC2
        }
        return ok;
    }
    bool load_state(FILE* f) {
        uint32_t magic = 0, ld = 0; int fm = -1, algo = -1, n = -1, nf = -1;
        if (!(ck_read_pod(f, magic) && ck_read_pod(f, ld) && ck_read_pod(f, fm) && ck_read_pod(f, algo)
              && ck_read_pod(f, n) && ck_read_pod(f, nf))) return false;
        if (magic != 0x4D445354 || ld != sizeof(long double) || fm != ferrite_model || algo != pr2d_algo
            || n != N || nf != n_fer) return false;
        bool ok = ck_read_pod(f, t) && ck_read_pod(f, p_mag_dynamics) && ck_read_pod(f, p_num_residual)
               && ck_read_vec(f, Ey) && ck_read_vec(f, Ez) && ck_read_vec(f, Hy) && ck_read_vec(f, Hz);
        if (!ok) return false;
        if (ferrite_model == JA) ok = ck_read_vec(f, M_irr) && ck_read_vec(f, M_field);
        else if (ferrite_model == LLG) ok = ck_read_vec(f, M_llg);
        else if (ferrite_model == Hybrid)
            ok = ck_read_vec(f, hyb_M_irr) && ck_read_vec(f, hyb_M_field) && ck_read_vec(f, hyb_M) && ck_read_vec(f, last_HzJA);
        else if (ferrite_model == Preisach) {
            ok = ck_read_vec(f, pr_M);
            for (int fi = 0; ok && fi < n_fer; ++fi)
                ok = (mo.preisach_solver == 1) ? ck_read_vec(f, pr_sx[fi]) : ck_read_vec(f, pr_state[fi]);   // FIX-HC
        } else if (ferrite_model == Preisach2D) {
            ok = ck_read_vec(f, pr_M);
            for (int fi = 0; ok && fi < n_fer; ++fi)
                ok = (pr2d_algo == PR2D_BITS) ? ck_read_vec(f, pr2d_bits[fi]) : ck_read_vec(f, pr2d_rows[fi]);
            for (int fi = 0; ok && mo.preisach_solver == 1 && fi < n_fer; ++fi) ok = ck_read_vec(f, pr2d_fr[fi]);    // FIX-HC2
        }
        return ok;
    }
};

// ---------------- C API для ctypes ----------------
#ifndef MENDRIVE_NO_C_API
extern "C" {

// Сигнатура совпадает с оригиналом (mendrive_ctypes.py работает без изменений).
// Preisach2D здесь использует PR2D_BITS (те же числа, что оригинальный алгоритм).
void* mendrive_create(int N, double a, double h_l, double h_r, double dt_frac,
                       int excitation_mode, int ferrite_model, int bias_orientation, double H0_bias,
                       double sigma_m_leak, double sigma_e_left, double sigma_e_ferrite,
                       double Ms, double a_JA, double alpha_JA, double k_JA, double c_JA,
                       int n_sub, int n_fp, int n_newton,
                       double Ms_llg, double gamma_llg, double alpha_llg, double skin_depth,
                       int n_hyst_pr, double Hc_mean_pr, double Hc_sigma_pr, double Hb_sigma_pr,
                       double sigma_m_leak_pr) {
    // FIX: исключение из конструктора (в т.ч. std::bad_alloc при нехватке памяти)
    // не должно пересекать границу extern "C" -- иначе std::terminate и падение
    // процесса Python/ядра Jupyter. Возвращаем nullptr и печатаем причину.
    try {
        // MODE: как в исходном ядре: 0 -> magnetic_right, любое другое -> electric_left;
        // поляризация POL_BOTH (обновляются все 4 компоненты) -- в точности прежнее поведение.
        const int exc = (excitation_mode == 0) ? EXC_JM_Z_RIGHT : EXC_JE_Y_LEFT;
        if (ferrite_model > Preisach2D) throw std::invalid_argument("старый API: ferrite_model 0..4 (Linear -- через mendrive_create_mode)");
        return new MenDriveSim(N, a, h_l, h_r, dt_frac, exc, ferrite_model,
                                bias_orientation, H0_bias, sigma_m_leak, sigma_e_left, sigma_e_ferrite,
                                Ms, a_JA, alpha_JA, k_JA, c_JA, n_sub, n_fp, n_newton,
                                Ms_llg, gamma_llg, alpha_llg, skin_depth,
                                n_hyst_pr, Hc_mean_pr, Hc_sigma_pr, Hb_sigma_pr, sigma_m_leak_pr,
                                PR2D_BITS, 1);
    } catch (const std::exception& e) {
        fprintf(stderr, "mendrive_create: %s\n", e.what());
        return nullptr;
    }
}
// Расширенный конструктор: выбор алгоритма Preisach2D (0=bits, 1=rows) и числа потоков.
void* mendrive_create_ex(int N, double a, double h_l, double h_r, double dt_frac,
                       int excitation_mode, int ferrite_model, int bias_orientation, double H0_bias,
                       double sigma_m_leak, double sigma_e_left, double sigma_e_ferrite,
                       double Ms, double a_JA, double alpha_JA, double k_JA, double c_JA,
                       int n_sub, int n_fp, int n_newton,
                       double Ms_llg, double gamma_llg, double alpha_llg, double skin_depth,
                       int n_hyst_pr, double Hc_mean_pr, double Hc_sigma_pr, double Hb_sigma_pr,
                       double sigma_m_leak_pr, int pr2d_algo, int n_threads) {
    try {
        const int exc = (excitation_mode == 0) ? EXC_JM_Z_RIGHT : EXC_JE_Y_LEFT;   // MODE: как в исходном ядре
        if (ferrite_model > Preisach2D) throw std::invalid_argument("старый API: ferrite_model 0..4 (Linear -- через mendrive_create_mode)");
        return new MenDriveSim(N, a, h_l, h_r, dt_frac, exc, ferrite_model,
                                bias_orientation, H0_bias, sigma_m_leak, sigma_e_left, sigma_e_ferrite,
                                Ms, a_JA, alpha_JA, k_JA, c_JA, n_sub, n_fp, n_newton,
                                Ms_llg, gamma_llg, alpha_llg, skin_depth,
                                n_hyst_pr, Hc_mean_pr, Hc_sigma_pr, Hb_sigma_pr, sigma_m_leak_pr,
                                pr2d_algo, n_threads);
    } catch (const std::exception& e) {
        fprintf(stderr, "mendrive_create_ex: %s\n", e.what());
        return nullptr;
    }
}

// MODE: НОВЫЙ конструктор (новое имя; старые mendrive_create/_ex не менялись).
//   excitation_mode: 0..7 (EXC_*: 0 jm_z_right, 1 je_y_left, 2 je_z_left, 3 jm_y_right,
//                    4 je_y_right, 5 je_z_right, 6 jm_z_left, 7 jm_y_left);
//   ferrite_model:   0..5 (5 = Linear);
//   polarization:    0 auto, 1 TE, 2 TM, 3 both (LLG/Hybrid -> всегда both).
void* mendrive_create_mode(int N, double a, double h_l, double h_r, double dt_frac,
                       int excitation_mode, int ferrite_model, int bias_orientation, double H0_bias,
                       double sigma_m_leak, double sigma_e_left, double sigma_e_ferrite,
                       double Ms, double a_JA, double alpha_JA, double k_JA, double c_JA,
                       int n_sub, int n_fp, int n_newton,
                       double Ms_llg, double gamma_llg, double alpha_llg, double skin_depth,
                       int n_hyst_pr, double Hc_mean_pr, double Hc_sigma_pr, double Hb_sigma_pr,
                       double sigma_m_leak_pr, int pr2d_algo, int n_threads,
                       int polarization, double src_k_phase, int src_sigma_fix,
                       double eps_left, double eps_ferrite, double mu_yy_lin, double mu_zz_lin) {
    try {
        ModeOptions mo;
        mo.polarization = polarization; mo.src_k_phase = src_k_phase; mo.src_sigma_fix = src_sigma_fix;
        mo.eps_left = eps_left; mo.eps_ferrite = eps_ferrite; mo.mu_yy_lin = mu_yy_lin; mo.mu_zz_lin = mu_zz_lin;
        return new MenDriveSim(N, a, h_l, h_r, dt_frac, excitation_mode, ferrite_model,
                                bias_orientation, H0_bias, sigma_m_leak, sigma_e_left, sigma_e_ferrite,
                                Ms, a_JA, alpha_JA, k_JA, c_JA, n_sub, n_fp, n_newton,
                                Ms_llg, gamma_llg, alpha_llg, skin_depth,
                                n_hyst_pr, Hc_mean_pr, Hc_sigma_pr, Hb_sigma_pr, sigma_m_leak_pr,
                                pr2d_algo, n_threads, mo);
    } catch (const std::exception& e) {
        fprintf(stderr, "mendrive_create_mode: %s\n", e.what());
        return nullptr;
    }
}
// MODE: фактическая поляризация (1 TE, 2 TM, 3 both) и текст пояснения (буфер вызывающего).
int mendrive_get_polarization(void* handle) { return handle ? static_cast<MenDriveSim*>(handle)->polarization : 0; }
int mendrive_get_mode_info(void* handle, char* buf, int buflen) {
    if (!handle || !buf || buflen <= 0) return 0;
    std::string sres = static_cast<MenDriveSim*>(handle)->mode_info();
    int n = (int)std::min<size_t>(sres.size(), (size_t)buflen - 1);
    std::memcpy(buf, sres.data(), (size_t)n); buf[n] = 0;
    return n;
}
int mendrive_get_N(void* handle) { return handle ? static_cast<MenDriveSim*>(handle)->N : 0; }
// FIELDS: один шаг (возвращает P_src = -<j.E> за шаг, БЕЗ деления на dt) и снимок полей:
// Ey, Ez -- длина N+1 (узлы xA, время t), Hy, Hz -- длина N (узлы xB, время t + dt/2).
double mendrive_step(void* handle, double omega0, double amp, double ramp_periods) {
    if (!handle) return 0.0;
    MenDriveSim* sim = static_cast<MenDriveSim*>(handle);
    return (double)sim->step_once(omega0, amp, ramp_periods, 2*M_PI/omega0);
}
int mendrive_get_fields(void* handle, double* Ey, double* Ez, double* Hy, double* Hz, double* t_out) {
    if (!handle) return 0;
    MenDriveSim* sim = static_cast<MenDriveSim*>(handle);
    for (int i = 0; i <= sim->N; ++i) { if (Ey) Ey[i] = (double)sim->Ey[i]; if (Ez) Ez[i] = (double)sim->Ez[i]; }
    for (int i = 0; i < sim->N; ++i) { if (Hy) Hy[i] = (double)sim->Hy[i]; if (Hz) Hz[i] = (double)sim->Hz[i]; }
    if (t_out) *t_out = (double)sim->t;
    return sim->N;
}
void mendrive_destroy(void* handle) { delete static_cast<MenDriveSim*>(handle); }
int mendrive_get_n_fer(void* handle) { return handle ? static_cast<MenDriveSim*>(handle)->n_fer : 0; }
double mendrive_get_dt(void* handle) { return handle ? (double)static_cast<MenDriveSim*>(handle)->dt : 0.0; }
double mendrive_get_dx(void* handle) { return handle ? (double)static_cast<MenDriveSim*>(handle)->dx : 0.0; }

// Прогон nsteps шагов, запись с record_start. probe_idx -- индекс внутри
// феррита для скалярных Hn/M/HzJA/MzJA. Буферы out_* должны быть выделены
// вызывающей стороной размером >= (nsteps - record_start).
// NOTE: интерфейс сохранён ради совместимости; автономная программа main.cpp
// эту функцию НЕ использует (она пишет результаты потоково на диск).
int mendrive_run(void* handle, double omega0, int nsteps, int record_start,
                  double amp, double ramp_periods, int probe_idx,
                  double* out_t, double* out_dTxx, double* out_Hn, double* out_P,
                  double* out_Mx, double* out_My, double* out_Mz,
                  double* out_HzJA, double* out_MzJA, double* out_Pdiss, int* out_blew_up) {
    MenDriveSim* sim = static_cast<MenDriveSim*>(handle);
    if (!sim) { if (out_blew_up) *out_blew_up = 1; return 0; }   // FIX: nullptr-handle
    double T = 2*M_PI/omega0;
    int rec_count = 0;
    *out_blew_up = 0;
    // FIX: в оригинале probe_idx не проверялся -> чтение за границей M_field/pr_M/...
    // при probe_idx >= n_fer (UB, возможное падение). Теперь ограничиваем.
    if (probe_idx < 0 || probe_idx >= sim->n_fer) {
        fprintf(stderr, "mendrive_run: probe_idx=%d вне [0,%d), использую 0\n", probe_idx, sim->n_fer);
        probe_idx = 0;
    }
    const bool have_probe = sim->n_fer > 0;
    const int gi = sim->probe_global_index(probe_idx);  // PERF: вычисляется один раз
    for (int n = 0; n < nsteps; ++n) {
        double P_step = sim->step_once(omega0, amp, ramp_periods, T);
        if (n >= record_start) {
            out_t[rec_count] = sim->t;
            // NOTE (ОШИБКА МАСШТАБА, оставлена ради совместимости с ноутбуком):
            // P_step -- уже мощность; деление на dt завышает P в 1/dt раз
            // (при N=160, dt=5e-4 -- в 2000 раз). main.cpp выводит обе величины:
            // P (как здесь) и P_src = P_step.
            out_P[rec_count] = P_step / sim->dt;
            out_dTxx[rec_count] = sim->Txx_at(sim->iR_A) - sim->Txx_at(sim->iL_A);
            out_Pdiss[rec_count] = (double)sim->dissipated_power_density();
            out_Hn[rec_count] = (gi >= 0) ? (double)sim->Hz[gi] : 0.0;
            if (!have_probe) {
                out_Mx[rec_count] = 0.0; out_My[rec_count] = 0.0; out_Mz[rec_count] = 0.0;
                out_HzJA[rec_count] = 0.0; out_MzJA[rec_count] = 0.0;
            } else if (sim->ferrite_model == JA) {
                out_My[rec_count] = sim->M_field[probe_idx];
                out_Mx[rec_count] = 0.0; out_Mz[rec_count] = 0.0;
                out_HzJA[rec_count] = 0.0; out_MzJA[rec_count] = 0.0;
            } else if (sim->ferrite_model == LLG) {
                Vec3 M = sim->M_llg[probe_idx];
                out_Mx[rec_count] = M.x; out_My[rec_count] = M.y; out_Mz[rec_count] = M.z;
                out_HzJA[rec_count] = 0.0; out_MzJA[rec_count] = 0.0;
            } else if (sim->ferrite_model == Hybrid) {
                Vec3 M = sim->hyb_M[probe_idx];
                out_Mx[rec_count] = M.x; out_My[rec_count] = M.y; out_Mz[rec_count] = M.z;
                out_HzJA[rec_count] = sim->last_HzJA[probe_idx];
                out_MzJA[rec_count] = sim->hyb_M_field[probe_idx];
            } else if (sim->ferrite_model == Linear) {   // MODE: у Linear нет состояния M
                out_Mx[rec_count] = 0.0; out_My[rec_count] = 0.0; out_Mz[rec_count] = 0.0;
                out_HzJA[rec_count] = 0.0; out_MzJA[rec_count] = 0.0;
            } else { // Preisach Preisach2D
                out_My[rec_count] = (double)sim->pr_M[probe_idx];
                out_Mx[rec_count] = 0.0; out_Mz[rec_count] = 0.0;
                out_HzJA[rec_count] = 0.0; out_MzJA[rec_count] = 0.0;
            }
            rec_count++;
        }
        if (!sim->fields_finite()) { *out_blew_up = 1; break; }
    }
    return rec_count;
}

} // extern "C"
#endif // MENDRIVE_NO_C_API
