#include "gnc/entry_guidance.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace gnc {

namespace {
constexpr double kHstep = 250.0;
double wrap_pi(double a) {
    while (a > std::numbers::pi) a -= 2.0 * std::numbers::pi;
    while (a < -std::numbers::pi) a += 2.0 * std::numbers::pi;
    return a;
}
}  // namespace

EntryGuidance::EntryGuidance(const VehicleParams& vp, const earth::Site& site, const Vec3& target_ned,
                             const EntryGuidanceConfig& cfg)
    : vp_(vp), site_(site), target_(target_ned), cfg_(cfg) {
    const int n = static_cast<int>(130000.0 / kHstep) + 1;
    lnrho_.resize(static_cast<std::size_t>(n));
    asound_.resize(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const AtmoState s = us76(i * kHstep);
        lnrho_[static_cast<std::size_t>(i)] = std::log(s.rho);
        asound_[static_cast<std::size_t>(i)] = s.a;
    }
    const double a = cfg_.alpha_deg * kDeg2Rad;
    for (std::size_t i = 0; i < 64; ++i) {
        double cn, ca;
        tables_.coeffs(0.4 * static_cast<double>(i), a, cn, ca);
        cl_tab_[i] = cn * std::cos(a) - ca * std::sin(a);
        cd_tab_[i] = cn * std::sin(a) + ca * std::cos(a);
    }
}

double EntryGuidance::rho_model(double h) const {
    const double x = std::max(h, 0.0) / kHstep;
    const std::size_t n = lnrho_.size();
    if (x >= static_cast<double>(n - 1)) {
        const double slope = lnrho_[n - 1] - lnrho_[n - 2];
        return std::exp(lnrho_[n - 1] + slope * (x - static_cast<double>(n - 1)));
    }
    const auto i = static_cast<std::size_t>(x);
    const double t = x - static_cast<double>(i);
    return std::exp(lnrho_[i] + t * (lnrho_[i + 1] - lnrho_[i]));
}

void EntryGuidance::lift_drag(double mach, double& cl, double& cd) const {
    const double xm = std::clamp(mach / 0.4, 0.0, 63.0 - 1e-9);
    const auto im = static_cast<std::size_t>(xm);
    const double tm = xm - static_cast<double>(im);
    cl = cl_tab_[im] + tm * (cl_tab_[im + 1] - cl_tab_[im]);
    cd = cd_tab_[im] + tm * (cd_tab_[im + 1] - cd_tab_[im]);
}

PredictResult EntryGuidance::predict(double r, double V, double gamma, double bank, double mass,
                                     double lat, double az) const {
    struct S { double r, V, g, s, lat, az; };
    const double S_m = vp_.s_ref / mass;
    PredictResult out;
    auto f = [&](const S& x, double& qdot, double& qdyn, bool eval_loads) {
        const double h = x.r - earth::kRadius;
        const double rho = k_rho_ * rho_model(h);
        const std::size_t ia = std::min(asound_.size() - 1, static_cast<std::size_t>(std::max(h, 0.0) / kHstep));
        double cl, cd;
        lift_drag(x.V / asound_[ia], cl, cd);
        qdyn = 0.5 * rho * x.V * x.V;
        qdot = (eval_loads && h > 25000.0 && h < 92000.0 && x.V > 2200.0)
                   ? (kSuttonGravesK * std::sqrt(rho / vp_.nose_radius) * std::pow(x.V, 3.08))
                   : 0.0;
        const double D = qdyn * S_m * cd, L = qdyn * S_m * cl;
        const double fade = std::clamp((h - cfg_.bank_fade_bottom) / (cfg_.bank_fade_top - cfg_.bank_fade_bottom), 0.0, 1.0);
        const double sig = bank * fade;
        const double clat = std::cos(x.lat), slat = std::sin(x.lat);
        const double c_cor = 2.0 * earth::kOmega * clat * std::sin(x.az);
        const double r_re = earth::kRadius / x.r;
        const double g_j2 = earth::kMu / (x.r * x.r) *
                            (1.0 - 1.5 * earth::kJ2 * (r_re * r_re) * (3.0 * slat * slat - 1.0));
        const double g_eff = g_j2 - earth::kOmega * earth::kOmega * x.r * clat * clat;
        const double cg = std::cos(x.g), sg = std::sin(x.g);
        const double sdot = x.V * cg * r_re;
        const double dlat = (sdot / earth::kRadius) * std::cos(x.az);
        const double daz = (sdot / earth::kRadius) * std::sin(x.az) * std::tan(std::clamp(x.lat, -1.4, 1.4));
        return S{x.V * sg, -D - g_eff * sg,
                 L * std::cos(sig) / x.V + (x.V / x.r - g_eff / x.V) * cg + c_cor,
                 sdot, dlat, daz};
    };
    S x{r, V, gamma, 0.0, lat, az};
    double t = 0.0;
    const double r_end = earth::kRadius + cfg_.h_final;
    while (t < 4000.0) {
        const double h = x.r - earth::kRadius;
        const double dt = h > 80000.0 ? 4.0 : (h > 20000.0 ? 2.0 : 1.0);
        double qd, qq, d1, d2;
        const S k1 = f(x, qd, qq, true);
        out.peak_qdot = std::max(out.peak_qdot, qd);
        out.peak_qdyn = std::max(out.peak_qdyn, qq);
        auto add = [](const S& a, const S& k, double sc) {
            return S{a.r + k.r * sc, std::max(a.V + k.V * sc, 1.0), a.g + k.g * sc, a.s + k.s * sc,
                     a.lat + k.lat * sc, a.az + k.az * sc};
        };
        const S k2 = f(add(x, k1, 0.5 * dt), d1, d2, false);
        const S k3 = f(add(x, k2, 0.5 * dt), d1, d2, false);
        const S k4 = f(add(x, k3, dt), d1, d2, false);
        S xn{x.r + dt / 6.0 * (k1.r + 2 * k2.r + 2 * k3.r + k4.r),
             std::max(1.0, x.V + dt / 6.0 * (k1.V + 2 * k2.V + 2 * k3.V + k4.V)),
             x.g + dt / 6.0 * (k1.g + 2 * k2.g + 2 * k3.g + k4.g),
             x.s + dt / 6.0 * (k1.s + 2 * k2.s + 2 * k3.s + k4.s),
             x.lat + dt / 6.0 * (k1.lat + 2 * k2.lat + 2 * k3.lat + k4.lat),
             x.az + dt / 6.0 * (k1.az + 2 * k2.az + 2 * k3.az + k4.az)};
        xn.g = std::clamp(xn.g, -0.5 * std::numbers::pi, 0.5 * std::numbers::pi);
        if (xn.r <= r_end) {
            const double fr = (x.r - r_end) / std::max(x.r - xn.r, 1e-9);
            out.range = x.s + fr * (xn.s - x.s);
            out.tof = t + fr * dt;
            return out;
        }
        if (xn.r > earth::kRadius + 140000.0) { out.range = 1e8; out.tof = t; return out; }
        x = xn;
        t += dt;
    }
    out.range = x.s;
    out.tof = t;
    return out;
}

double EntryGuidance::range_to_target(const Vec3& p) const {
    const Vec3 a = site_.radius_vector(p), b = site_.radius_vector(target_);
    return earth::kRadius * std::atan2(norm(cross(a, b)), dot(a, b));
}

double EntryGuidance::heading_error(const Vec3& p, const Vec3& v) const {
    const Vec3 up = site_.up_ned(p);
    const Vec3 e = normalized(cross(site_.spin_axis_ned(), up));
    const Vec3 n = cross(up, e);
    const double psi_v = std::atan2(dot(v, e), dot(v, n));
    const Vec3 rt = site_.radius_vector(target_);
    const Vec3 tdir = rt - up * dot(rt, up);
    const double brg = std::atan2(dot(tdir, e), dot(tdir, n));
    return wrap_pi(brg - psi_v);
}

EntryCommand EntryGuidance::update(double t, const Vec3& p, const Vec3& v, double mass, double f_meas) {
    if (t < next_t_) return cmd_;
    next_t_ = t + 1.0 / cfg_.rate_hz;
    const Vec3 rc = site_.radius_vector(p);
    const double r = norm(rc), h = r - earth::kRadius, V = norm(v);
    const double gamma = std::asin(std::clamp(dot(v, rc) / (r * V), -1.0, 1.0));
    cmd_.range_to_go = range_to_target(p);
    cmd_.heading_error = heading_error(p, v);
    cmd_.alpha = cfg_.alpha_deg * kDeg2Rad;

    // Drag-derived density ratio: measured aero acceleration vs. model at the same state.
    {
        const std::size_t ia = std::min(asound_.size() - 1, static_cast<std::size_t>(std::max(h, 0.0) / kHstep));
        double cl, cd;
        lift_drag(V / asound_[ia], cl, cd);
        const double q_model = 0.5 * rho_model(h) * V * V;
        if (q_model > 300.0) {
            const double a_model = q_model * vp_.s_ref * std::sqrt(cl * cl + cd * cd) / mass;
            const double km = std::clamp(f_meas / a_model, 0.4, 2.0);
            k_rho_ += 0.05 * (km - k_rho_);
        }
    }
    cmd_.density_ratio = k_rho_;
    const double fade = std::clamp((h - cfg_.bank_fade_bottom) / (cfg_.bank_fade_top - cfg_.bank_fade_bottom), 0.0, 1.0);

    if (open_loop_ && !open_loop_->empty()) {
        const auto& P = *open_loop_;
        double b = P.back()[1];
        for (std::size_t i = 1; i < P.size(); ++i)
            if (t <= P[i][0]) {
                const double s = (t - P[i - 1][0]) / std::max(P[i][0] - P[i - 1][0], 1e-9);
                b = P[i - 1][1] + std::clamp(s, 0.0, 1.0) * (P[i][1] - P[i - 1][1]);
                break;
            }
        cmd_.bank = b * fade;
        return cmd_;
    }

    if (h > cfg_.bank_fade_top && t >= next_mag_t_) {
        next_mag_t_ = t + 1.0;
        const Vec3 up = rc * (1.0 / r);
        const double lat = std::asin(std::clamp(dot(up, site_.spin_axis_ned()), -1.0, 1.0));
        const Vec3 east = normalized(cross(site_.spin_axis_ned(), up));
        const Vec3 north = cross(up, east);
        const double az = std::atan2(dot(v, east), dot(v, north));
        const double smin = cfg_.sigma_min_deg * kDeg2Rad, smax = cfg_.sigma_max_deg * kDeg2Rad;
        int evals = 0;
        auto F = [&](double s) { ++evals; return predict(r, V, gamma, s, mass, lat, az).range - cmd_.range_to_go; };
        double a = std::max(smin, mag_ - 8.0 * kDeg2Rad), b = std::min(smax, mag_ + 8.0 * kDeg2Rad);
        double fa = F(a), fb = F(b);
        if (fa * fb > 0.0) {
            if (a > smin) { a = smin; fa = F(a); }
            if (fa * fb > 0.0 && b < smax) { b = smax; fb = F(b); }
        }
        double sol;
        if (fa * fb > 0.0) {
            sol = (fa < 0.0) ? smin : smax;   // corridor-limited: saturate toward the reachable bound
        } else {
            // Brent: inverse quadratic / secant steps safeguarded by bisection.
            double c = a, fc = fa, d = b - a, e = d;
            const double tol = cfg_.brent_tol_deg * kDeg2Rad;
            for (int it = 0; it < 40; ++it) {
                if (fb * fc > 0.0) { c = a; fc = fa; d = e = b - a; }
                if (std::fabs(fc) < std::fabs(fb)) { a = b; b = c; c = a; fa = fb; fb = fc; fc = fa; }
                const double m = 0.5 * (c - b);
                if (std::fabs(m) <= tol || fb == 0.0) break;
                if (std::fabs(e) >= tol && std::fabs(fa) > std::fabs(fb)) {
                    double pp, qq;
                    const double s = fb / fa;
                    if (a == c) { pp = 2.0 * m * s; qq = 1.0 - s; }
                    else {
                        const double q0 = fa / fc, rr = fb / fc;
                        pp = s * (2.0 * m * q0 * (q0 - rr) - (b - a) * (rr - 1.0));
                        qq = (q0 - 1.0) * (rr - 1.0) * (s - 1.0);
                    }
                    if (pp > 0.0) qq = -qq; else pp = -pp;
                    if (2.0 * pp < std::min(3.0 * m * qq - std::fabs(tol * qq), std::fabs(e * qq))) { e = d; d = pp / qq; }
                    else { d = m; e = m; }
                } else { d = m; e = m; }
                a = b; fa = fb;
                b += (std::fabs(d) > tol) ? d : std::copysign(tol, m);
                fb = F(b);
            }
            sol = b;
        }
        PredictResult pr = predict(r, V, gamma, sol, mass, lat, az);
        ++evals;
        cmd_.constraint_active = false;
        if (pr.peak_qdot > cfg_.qdot_max || pr.peak_qdyn > cfg_.qdyn_max) {
            // Less bank = more vertical lift = shallower descent: bisect for the largest admissible bank.
            double lo = smin, hi = sol;
            for (int i = 0; i < 7; ++i) {
                const double mid = 0.5 * (lo + hi);
                const PredictResult pm = predict(r, V, gamma, mid, mass, lat, az);
                ++evals;
                if (pm.peak_qdot > cfg_.qdot_max || pm.peak_qdyn > cfg_.qdyn_max) hi = mid; else lo = mid;
            }
            sol = lo;
            pr = predict(r, V, gamma, sol, mass, lat, az);
            cmd_.constraint_active = true;
        }
        mag_ = sol;
        cmd_.predicted_range = pr.range;
        cmd_.peak_qdot = pr.peak_qdot;
        cmd_.peak_qdyn = pr.peak_qdyn;
        cmd_.brent_evals = evals;
    }

    // Tighten low-speed heading deadband so crossrange converges well before bank fade-out.
    cmd_.deadband = (0.45 + 1.8 * std::clamp((V - 1200.0) / 6300.0, 0.0, 1.0)) * kDeg2Rad;
    if (!sign_init_) { sign_ = (cmd_.heading_error >= 0.0) ? 1.0 : -1.0; sign_init_ = true; }
    if (h > cfg_.bank_fade_top + 500.0 && cmd_.heading_error * sign_ < 0.0 &&
        std::fabs(cmd_.heading_error) > cmd_.deadband) {
        sign_ = -sign_;
        ++cmd_.reversals;
    }
    cmd_.bank = sign_ * mag_ * fade;
    return cmd_;
}

BellyFlopSteering::BellyFlopSteering(const VehicleParams& vp, const Vec3& aim, double flip_heading)
    : vp_(vp), aim_(aim), flip_heading_(flip_heading) {}

double BellyFlopSteering::cl_sub(double alpha) const {
    double cn, ca;
    tables_.coeffs(0.2, alpha, cn, ca);
    return cn * std::cos(alpha) - ca * std::sin(alpha);
}

BellyFlopCommand BellyFlopSteering::update(const Vec3& p, const Vec3& v, double h, double rho, double mass) {
    BellyFlopCommand c;
    const Vec3 vh = vec3(v[0], v[1], 0.0);
    const Vec3 e = vec3(aim_[0] - p[0], aim_[1] - p[1], 0.0);
    if (!init_) { heading_ = std::atan2(vh[1], vh[0]); init_ = true; }
    const double vz = std::max(v[2], 20.0);
    const double tgo = std::max((h - 400.0) / vz, 5.0);
    Vec3 vdes = e * (1.0 / std::clamp(0.25 * tgo, 6.0, 20.0));
    const double vn = norm(vdes);
    if (vn > 28.0) vdes = vdes * (28.0 / vn);
    const Vec3 ades = (vdes - vh) * (1.0 / 4.0);
    const double qS_m = 0.5 * rho * dot(v, v) * vp_.s_ref / mass;

    double hdg_cmd = heading_, a_l = 0.0;
    if (h > 1420.0) {
        const double an = norm(ades);
        if (an > 0.05) hdg_cmd = std::atan2(ades[1], ades[0]);
        const double dpsi = std::remainder(hdg_cmd - heading_, 2.0 * std::numbers::pi);
        a_l = an * std::max(std::cos(dpsi), 0.0);
    } else {
        const Vec3 nf = vec3(std::cos(flip_heading_), std::sin(flip_heading_), 0.0);
        const Vec3 ef = vec3(-nf[1], nf[0], 0.0);
        const double aa = dot(ades, nf), ac = dot(ades, ef);
        const double sg = aa >= 0.0 ? 1.0 : -1.0;
        const double yaw_lim = std::clamp((h - 1080.0) / 340.0, 0.0, 1.0) * 24.0 * kDeg2Rad;
        const double off = std::clamp(std::atan2(ac * sg, std::fabs(aa) + 0.05), -yaw_lim, yaw_lim);
        hdg_cmd = flip_heading_ + off;
        a_l = sg * std::sqrt(aa * aa + ac * ac);
    }
    const double dpsi = std::remainder(hdg_cmd - heading_, 2.0 * std::numbers::pi);
    heading_ += std::clamp(dpsi, -2.5 * kDeg2Rad, 2.5 * kDeg2Rad);  // 25 deg/s at the 10 Hz call rate
    // Smoothly invert subsonic C_L(alpha) with low-pass filtering to avoid belly-flop pitch hunting.
    const double cl_req = qS_m > 1e-6 ? std::clamp(a_l / qS_m, -0.22, 0.28) : 0.0;
    double lo = 62.0, hi = 88.0;
    for (int it = 0; it < 12; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (cl_sub(mid * kDeg2Rad) > cl_req) lo = mid; else hi = mid;
    }
    const double alpha_tgt = 0.5 * (lo + hi) * kDeg2Rad;
    alpha_filt_ += 0.25 * (alpha_tgt - alpha_filt_);
    c.alpha = alpha_filt_;
    c.heading = heading_;
    c.lift_dir_h = vec3(std::cos(heading_), std::sin(heading_), 0.0);
    return c;
}

}  // namespace gnc
