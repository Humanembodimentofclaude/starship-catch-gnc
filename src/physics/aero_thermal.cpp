#include "physics/aero_thermal.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace gnc {

namespace {
constexpr double kR = 287.053;          // J/(kg K), dry air
constexpr double kGamma = 1.4;
constexpr double kG0 = 9.80665;
constexpr double kR0 = 6356766.0;       // m, US76 effective Earth radius for geopotential height

constexpr std::array<double, 8> kHb = {0.0, 11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0, 84852.0};
constexpr std::array<double, 7> kLb = {-0.0065, 0.0, 0.0010, 0.0028, 0.0, -0.0028, -0.0020};

struct Layers {
    std::array<double, 8> T{}, P{};
    Layers() {
        T[0] = 288.15;
        P[0] = 101325.0;
        for (std::size_t i = 0; i < 7; ++i) {
            const double dh = kHb[i + 1] - kHb[i];
            T[i + 1] = T[i] + kLb[i] * dh;
            if (kLb[i] == 0.0) P[i + 1] = P[i] * std::exp(-kG0 * dh / (kR * T[i]));
            else P[i + 1] = P[i] * std::pow(T[i + 1] / T[i], -kG0 / (kR * kLb[i]));
        }
    }
};
const Layers& layers() { static const Layers L; return L; }

// US76 reference values above 86 km (geometric km, K, kg/m^3).
constexpr std::array<double, 10> kUz = {86, 90, 95, 100, 105, 110, 115, 120, 125, 130};
constexpr std::array<double, 10> kUt = {186.87, 186.87, 188.42, 195.08, 208.84, 240.0, 300.0, 360.0, 417.23, 469.27};
constexpr std::array<double, 10> kUr = {6.958e-6, 3.416e-6, 1.393e-6, 5.604e-7, 2.325e-7, 9.708e-8, 4.289e-8, 2.222e-8, 1.291e-8, 8.152e-9};

template <std::size_t N>
double interp_knots(const std::array<double, N>& x, const std::array<double, N>& y, double v) {
    if (v <= x[0]) return y[0];
    if (v >= x[N - 1]) return y[N - 1];
    std::size_t i = 0;
    while (v > x[i + 1]) ++i;
    const double t = (v - x[i]) / (x[i + 1] - x[i]);
    return y[i] + t * (y[i + 1] - y[i]);
}

constexpr std::array<double, 8> kMk = {0.0, 0.6, 0.9, 1.2, 2.0, 3.0, 6.0, 25.0};
constexpr std::array<double, 8> kCn90 = {1.32, 1.34, 1.45, 1.55, 1.60, 1.63, 1.658, 1.658};
constexpr std::array<double, 8> kCa0 = {0.07, 0.07, 0.10, 0.16, 0.14, 0.13, 0.12, 0.12};
constexpr std::array<double, 8> kCaf = {0.277, 0.27, 0.22, 0.15, 0.08, 0.05, 0.023, 0.023};
constexpr std::array<double, 8> kCma = {0.22, 0.22, 0.25, 0.28, 0.26, 0.24, 0.22, 0.22};
constexpr std::array<double, 8> kFeff = {1.0, 1.0, 0.95, 0.85, 0.80, 0.75, 0.70, 0.70};

double smoothstep(double e0, double e1, double x) {
    const double t = std::clamp((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}
}  // namespace

AtmoState us76(double h) {
    AtmoState s{};
    if (h < 86000.0) {
        const Layers& L = layers();
        const double hc = std::max(h, -500.0);
        const double H = kR0 * hc / (kR0 + hc);
        std::size_t i = 0;
        while (i < 6 && H >= kHb[i + 1]) ++i;
        const double dh = H - kHb[i];
        s.T = L.T[i] + kLb[i] * dh;
        if (kLb[i] == 0.0) s.p = L.P[i] * std::exp(-kG0 * dh / (kR * L.T[i]));
        else s.p = L.P[i] * std::pow(s.T / L.T[i], -kG0 / (kR * kLb[i]));
        s.rho = s.p / (kR * s.T);
    } else {
        const double zk = h * 1e-3;
        if (zk >= 130.0) {
            const double Hs = (kUz[9] - kUz[8]) / std::log(kUr[8] / kUr[9]);
            s.rho = kUr[9] * std::exp(-(zk - 130.0) / Hs);
            s.T = kUt[9];
        } else {
            std::size_t i = 0;
            while (zk > kUz[i + 1]) ++i;
            const double t = (zk - kUz[i]) / (kUz[i + 1] - kUz[i]);
            s.rho = std::exp(std::log(kUr[i]) + t * (std::log(kUr[i + 1]) - std::log(kUr[i])));
            s.T = kUt[i] + t * (kUt[i + 1] - kUt[i]);
        }
        s.p = s.rho * kR * s.T;
    }
    s.a = std::sqrt(kGamma * kR * s.T);
    return s;
}

WindField::WindField(const WindConfig& cfg, std::uint64_t seed) : cfg_(cfg), rng_(seed) {}

void WindField::step(double dt, double h, double airspeed) {
    double sigma, L;
    if (h < 600.0) { sigma = 1.2; L = std::max(30.0, h); }
    else if (h < 10000.0) { sigma = 0.8; L = 500.0; }
    else if (h < 30000.0) { sigma = 0.4; L = 800.0; }
    else { sigma = 0.08; L = 1000.0; }
    sigma *= cfg_.turbulence_scale;
    const double tau = L / std::max(airspeed, 10.0);
    const double a = std::exp(-dt / tau);
    const double b = sigma * std::sqrt(std::max(0.0, 1.0 - a * a));
    turb_[0] = a * turb_[0] + b * rng_.normal();
    turb_[1] = a * turb_[1] + b * rng_.normal();
    turb_[2] = a * turb_[2] + 0.5 * b * rng_.normal();
}

Vec3 WindField::mean_wind(double h) const {
    auto dir = [](double deg) { const double r = deg * kDeg2Rad; return vec3(std::cos(r), std::sin(r), 0.0); };
    Vec3 w = Vec3::zero();
    const double dj = (h - 13000.0) / 2500.0;
    w += dir(cfg_.jet_dir_deg) * (cfg_.jet_speed * std::exp(-dj * dj));
    if (h > 0.0 && h < 3000.0) {
        const double prof = std::pow(std::max(h, 1.0) / 100.0, 1.0 / 7.0) * (1.0 - smoothstep(1500.0, 3000.0, h));
        w += dir(cfg_.surface_dir_deg) * (cfg_.surface_speed * prof);
    }
    if (cfg_.shear_speed != 0.0) {
        // Full-strength coastal shear below shear_base, fading to zero at shear_top.
        const double s = 1.0 - smoothstep(cfg_.shear_base, cfg_.shear_top, h);
        w += dir(cfg_.shear_dir_deg) * (cfg_.shear_speed * s);
    }
    return w;
}

Vec3 WindField::wind(double h, double t) const {
    Vec3 w = mean_wind(h) + turb_;
    const double tg = t - gust_t0_;
    if (tg >= 0.0 && tg <= gust_dur_) {
        const double r = gust_dir_ * kDeg2Rad;
        const double shape = 0.5 * (1.0 - std::cos(2.0 * std::numbers::pi * tg / gust_dur_));
        w += vec3(std::cos(r), std::sin(r), 0.0) * (gust_amp_ * shape);
    }
    return w;
}

void WindField::inject_gust(double t0, double amplitude, double dir_deg, double duration) {
    gust_t0_ = t0;
    gust_amp_ = amplitude;
    gust_dir_ = dir_deg;
    gust_dur_ = duration;
}

AeroTables::AeroTables() {
    mach_ = {0.0, 0.4, 0.6, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0, 16.0, 25.0};
    for (int j = 0; j < kNa; ++j) alpha_[static_cast<std::size_t>(j)] = 5.0 * j * kDeg2Rad;
    for (int i = 0; i < kNm; ++i) {
        const double M = mach_[static_cast<std::size_t>(i)];
        const double cn90 = interp_knots(kMk, kCn90, M);
        const double ca0 = interp_knots(kMk, kCa0, M);
        const double caf = interp_knots(kMk, kCaf, M);
        for (int j = 0; j < kNa; ++j) {
            const double a = alpha_[static_cast<std::size_t>(j)];
            const double sa = std::sin(a);
            // Crossflow normal force ~ sin^1.5 (Newtonian blend); axial = nose/base + flap drag.
            cn_[static_cast<std::size_t>(i * kNa + j)] = cn90 * std::pow(std::max(sa, 0.0), 1.5);
            ca_[static_cast<std::size_t>(i * kNa + j)] = ca0 * std::cos(a) + caf * sa * sa;
        }
    }
}

double AeroTables::ca0(double mach) const { return interp_knots(kMk, kCa0, mach); }
double AeroTables::cm_alpha(double mach) const { return interp_knots(kMk, kCma, mach); }
double AeroTables::flap_eff_mach(double mach) const { return interp_knots(kMk, kFeff, mach); }

void AeroTables::coeffs(double mach, double alpha, double& cn, double& ca) const {
    const double pi = std::numbers::pi;
    double a = std::clamp(alpha, 0.0, pi);
    bool mirror = false;
    if (a > 0.5 * pi) { a = pi - a; mirror = true; }   // tail-first flow uses the AoA-supplement
    const double M = std::clamp(mach, 0.0, 25.0);
    int i = 0;
    while (i < kNm - 2 && M > mach_[static_cast<std::size_t>(i + 1)]) ++i;
    const double tm = (M - mach_[static_cast<std::size_t>(i)]) / (mach_[static_cast<std::size_t>(i + 1)] - mach_[static_cast<std::size_t>(i)]);
    const double step = 5.0 * kDeg2Rad;
    int j = std::min(static_cast<int>(a / step), kNa - 2);
    const double ta = (a - alpha_[static_cast<std::size_t>(j)]) / step;
    auto at = [&](const std::array<double, kNm * kNa>& t, int ii, int jj) { return t[static_cast<std::size_t>(ii * kNa + jj)]; };
    auto bil = [&](const std::array<double, kNm * kNa>& t) {
        const double c0 = at(t, i, j) + ta * (at(t, i, j + 1) - at(t, i, j));
        const double c1 = at(t, i + 1, j) + ta * (at(t, i + 1, j + 1) - at(t, i + 1, j));
        return c0 + tm * (c1 - c0);
    };
    cn = bil(cn_);
    ca = bil(ca_);
    if (mirror) ca -= 2.0 * ca0(M) * std::cos(a);
}

AeroOutput AeroModel::evaluate(const AeroInput& in) const {
    AeroOutput o;
    const Vec3& v = in.v_air_body;
    const double V = norm(v);
    if (V < 0.5) return o;
    const double pi = std::numbers::pi;
    o.q_dyn = 0.5 * in.rho * V * V;
    o.mach = V / in.a_sound;
    o.alpha = std::acos(std::clamp(v[0] / V, -1.0, 1.0));
    const double vyz = std::sqrt(v[1] * v[1] + v[2] * v[2]);
    Vec3 c = vec3(0.0, 0.0, 1.0);
    if (vyz > 1e-9 * V) c = vec3(0.0, v[1] / vyz, v[2] / vyz);
    o.phi = 0.0;
    o.beta = std::asin(std::clamp(v[1] / V, -1.0, 1.0));

    double cn, ca;
    tables_.coeffs(o.mach, o.alpha, cn, ca);
    cn *= in.cd_scale;
    ca *= in.cd_scale;
    const double qS = o.q_dyn * vp_.s_ref;
    o.force_body = vec3(-ca * qS, -cn * qS * c[1], -cn * qS * c[2]);
    const double sa = std::sin(o.alpha), ca_ = std::cos(o.alpha);
    o.cl = cn * ca_ - ca * sa;
    o.cd = cn * sa + ca * ca_;

    const double qSL = qS * vp_.l_ref;
    const double a1 = mc.trim_alpha_deg * kDeg2Rad, a2 = mc.unstable_alpha_deg * kDeg2Rad, a3 = mc.tail_alpha_deg * kDeg2Rad;
    const double g = -tables_.cm_alpha(o.mach) * (o.alpha - a1) * (o.alpha - a2) * (o.alpha - a3) / ((a1 - a2) * (a1 - a3));
    const double cm0 = mc.cm_max * std::tanh(g / mc.cm_max);
    const double exposure = std::min(1.0, vyz / (0.02 * V));
    const Vec3 axis = vec3(0.0, c[2], -c[1]);  // crossflow x body-x: pitch axis of the crossflow plane
    Vec3 M = axis * (cm0 * qSL * exposure);

    const double fe = in.flap_effectiveness * tables_.flap_eff_mach(o.mach) * std::max(sa, 0.0);
    M[0] += qSL * fe * mc.cl_delta * in.flaps.roll * kDeg2Rad;
    M[1] += qSL * fe * mc.cm_delta * in.flaps.pitch * kDeg2Rad;
    M[2] += qSL * fe * mc.cn_delta * in.flaps.yaw * kDeg2Rad;

    // Flap dihedral roll and weathercocking yaw stability scale with flap deployment
    // (full at 45 deg belly-flop, near-axisymmetric when flaps fold flush to 15 deg during hover).
    const double flap_open = std::clamp((in.flaps.collective + 30.0) / 30.0, 0.05, 1.0);
    M[0] -= qSL * mc.cl_phi * flap_open * c[1] * sa * sa;
    const double wb = 1.0 - smoothstep(95.0 * kDeg2Rad, 120.0 * kDeg2Rad, o.alpha);
    M[2] += qSL * mc.cn_beta * flap_open * o.beta * wb;

    const double k = qSL * vp_.l_ref / (2.0 * V);
    M[0] += k * mc.cl_p * in.omega_body[0];
    M[1] += k * mc.cm_q * in.omega_body[1];
    M[2] += k * mc.cn_r * in.omega_body[2];
    o.moment_body = M;
    (void)pi;
    return o;
}

Vec3 AeroModel::flap_torque_per_deg(double q_dyn, double mach, double alpha, int channel, double eff) const {
    const double qSL = q_dyn * vp_.s_ref * vp_.l_ref;
    const double fe = eff * tables_.flap_eff_mach(mach) * std::max(std::sin(alpha), 0.0) * kDeg2Rad;
    Vec3 t = Vec3::zero();
    if (channel == 0) t[1] = qSL * fe * mc.cm_delta;
    if (channel == 1) t[0] = qSL * fe * mc.cl_delta;
    if (channel == 2) t[2] = qSL * fe * mc.cn_delta;
    return t;
}

HeatingState heating(double rho, double v, double nose_radius, double plasma_crit) {
    HeatingState h;
    if (rho <= 0.0 || v <= 0.0) return h;
    h.q_conv = kSuttonGravesK * std::sqrt(rho / nose_radius) * std::pow(v, 3.08);
    h.t_wall = std::pow(h.q_conv / (kEmissivity * kStefanBoltzmann), 0.25);
    h.plasma = std::sqrt(rho) * std::pow(v, 3.2);
    h.blackout = h.plasma > plasma_crit;
    return h;
}

}  // namespace gnc
