#include "gnc/scvx_flip.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

#include "math/autodiff.hpp"
#include "math/geodesy.hpp"

namespace gnc {

namespace {
// Nondimensionalization: length 100 m, time sqrt(100/g0), mass 1e5 kg -> acceleration in g0,
// force in 980.665 kN. Keeps every QP variable O(1) for ADMM conditioning.
constexpr double kLu = 100.0;
constexpr double kMu = 1.0e5;
const double kTu = std::sqrt(kLu / earth::kG0);
const double kVu = kLu / kTu;
constexpr double kFu = kMu * earth::kG0;
constexpr int NX = 7, NU = 3, NB = 25;
enum { OX = 0, OU = 7, OVP = 10, OVM = 17, OSK = 24 };
using D10 = Dual<double, 10>;
using Vec7 = Vec<7>;
using Mat7 = Mat<7, 7>;
using Mat73 = Mat<7, 3>;

struct Model {
    double alpha_m, kd;
};

template <typename T>
Vec<7, T> dyn(const Vec<7, T>& x, const Vec<3, T>& u, const Model& md) {
    using std::sqrt;
    Vec<7, T> d;
    const T m = x[6];
    const T sp = sqrt(x[3] * x[3] + x[4] * x[4] + x[5] * x[5] + T(1e-12));
    const T un = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2] + T(1e-12));
    const T im = T(1.0) / m;
    for (int i = 0; i < 3; ++i) {
        d[i] = x[3 + i];
        d[3 + i] = u[i] * im - T(md.kd) * sp * x[3 + i] * im;
    }
    d[5] = d[5] + T(1.0);   // gravity, +z down in units of g0
    d[6] = -T(md.alpha_m) * un;
    return d;
}

void eval_jac(const Vec7& x, const Vec3& u, const Model& md, Vec7& f, Mat7& A, Mat73& B) {
    Vec<7, D10> xd;
    Vec<3, D10> ud;
    for (int i = 0; i < 7; ++i) xd[i] = D10::variable(x[i], i);
    for (int i = 0; i < 3; ++i) ud[i] = D10::variable(u[i], 7 + i);
    const Vec<7, D10> fd = dyn(xd, ud, md);
    for (int i = 0; i < 7; ++i) {
        f[i] = fd[i].v;
        for (int j = 0; j < 7; ++j) A(i, j) = fd[i].d[static_cast<std::size_t>(j)];
        for (int j = 0; j < 3; ++j) B(i, j) = fd[i].d[static_cast<std::size_t>(7 + j)];
    }
}

struct Traj {
    std::vector<Vec7> x;
    std::vector<Vec3> u;
    double s = 1.0;
};

struct Disc {
    std::vector<Mat7> A;
    std::vector<Mat73> Bm, Bp;
    std::vector<Vec7> S, z, defect;
};

struct Aug {
    Vec7 x;
    Mat7 P;
    Mat73 Bm, Bp;
    Vec7 S;
};

Aug aug_add(const Aug& a, const Aug& k, double h) {
    Aug r;
    r.x = a.x + k.x * h;
    r.P = a.P + k.P * h;
    r.Bm = a.Bm + k.Bm * h;
    r.Bp = a.Bp + k.Bp * h;
    r.S = a.S + k.S * h;
    return r;
}

void discretize(const Traj& t, const Model& md, Disc& d, int nsub = 5) {
    const int N = static_cast<int>(t.x.size());
    const double dtau = 1.0 / (N - 1);
    d.A.resize(static_cast<std::size_t>(N - 1));
    d.Bm.resize(static_cast<std::size_t>(N - 1));
    d.Bp.resize(static_cast<std::size_t>(N - 1));
    d.S.resize(static_cast<std::size_t>(N - 1));
    d.z.resize(static_cast<std::size_t>(N - 1));
    d.defect.resize(static_cast<std::size_t>(N - 1));
    for (int k = 0; k < N - 1; ++k) {
        const auto uk = static_cast<std::size_t>(k);
        const Vec3& u0 = t.u[uk];
        const Vec3& u1 = t.u[uk + 1];
        auto deriv = [&](const Aug& a, double tl) {
            const double lp = tl / dtau, lm = 1.0 - lp;
            const Vec3 u = u0 * lm + u1 * lp;
            Vec7 f;
            Mat7 A;
            Mat73 B;
            eval_jac(a.x, u, md, f, A, B);
            Aug o;
            o.x = f * t.s;
            o.P = (A * a.P) * t.s;
            o.Bm = (A * a.Bm + B * lm) * t.s;
            o.Bp = (A * a.Bp + B * lp) * t.s;
            o.S = (A * a.S) * t.s + f;
            return o;
        };
        Aug a;
        a.x = t.x[uk];
        a.P = Mat7::identity();
        a.Bm = Mat73::zero();
        a.Bp = Mat73::zero();
        a.S = Vec7::zero();
        const double h = dtau / nsub;
        for (int s = 0; s < nsub; ++s) {
            const double tl = s * h;
            const Aug k1 = deriv(a, tl);
            const Aug k2 = deriv(aug_add(a, k1, 0.5 * h), tl + 0.5 * h);
            const Aug k3 = deriv(aug_add(a, k2, 0.5 * h), tl + 0.5 * h);
            const Aug k4 = deriv(aug_add(a, k3, h), tl + h);
            a.x = a.x + (k1.x + k2.x * 2.0 + k3.x * 2.0 + k4.x) * (h / 6.0);
            a.P = a.P + (k1.P + k2.P * 2.0 + k3.P * 2.0 + k4.P) * (h / 6.0);
            a.Bm = a.Bm + (k1.Bm + k2.Bm * 2.0 + k3.Bm * 2.0 + k4.Bm) * (h / 6.0);
            a.Bp = a.Bp + (k1.Bp + k2.Bp * 2.0 + k3.Bp * 2.0 + k4.Bp) * (h / 6.0);
            a.S = a.S + (k1.S + k2.S * 2.0 + k3.S * 2.0 + k4.S) * (h / 6.0);
        }
        d.A[uk] = a.P;
        d.Bm[uk] = a.Bm;
        d.Bp[uk] = a.Bp;
        d.S[uk] = a.S;
        d.z[uk] = a.x - a.P * t.x[uk] - a.Bm * u0 - a.Bp * u1 - a.S * t.s;
        d.defect[uk] = t.x[uk + 1] - a.x;
    }
}

double tilt_of(const Vec3& u) {
    const double n = norm(u);
    if (n < 1e-9) return 0.0;
    return std::acos(std::clamp(-u[2] / n, -1.0, 1.0));
}

void basis(const Vec3& d, Vec3& e1, Vec3& e2) {
    const Vec3 a = std::fabs(d[2]) < 0.9 ? vec3(0.0, 0.0, 1.0) : vec3(1.0, 0.0, 0.0);
    e1 = normalized(cross(d, a));
    e2 = cross(d, e1);
}

struct Weights {
    double w_tr;
};

}  // namespace

ScvxFlip::ScvxFlip(const VehicleParams& vp, const ScvxConfig& cfg) : vp_(vp), cfg_(cfg) {}

void ScvxSolution::sample(double t, Vec3& ro, Vec3& vo, Vec3& uo, double& mo) const {
    const int N = static_cast<int>(r.size());
    if (N < 2) { ro = Vec3::zero(); vo = Vec3::zero(); uo = Vec3::zero(); mo = 0.0; return; }
    const double dt = tf / (N - 1);
    const double tc = std::clamp(t, 0.0, tf);
    int k = std::min(static_cast<int>(tc / dt), N - 2);
    const double s = (tc - k * dt) / dt;
    const auto uk = static_cast<std::size_t>(k);
    // Cubic Hermite on position (consistent with node velocities), linear on v, u, m.
    const double h00 = 2 * s * s * s - 3 * s * s + 1, h10 = s * s * s - 2 * s * s + s;
    const double h01 = -2 * s * s * s + 3 * s * s, h11 = s * s * s - s * s;
    ro = r[uk] * h00 + v[uk] * (h10 * dt) + r[uk + 1] * h01 + v[uk + 1] * (h11 * dt);
    vo = v[uk] * (1.0 - s) + v[uk + 1] * s;
    uo = u[uk] * (1.0 - s) + u[uk + 1] * s;
    mo = m[uk] * (1.0 - s) + m[uk + 1] * s;
    if (t > tf) { ro = r.back() + v.back() * (t - tf); vo = v.back(); }
}

int ScvxSolution::engines_at(double t) const {
    const int N = static_cast<int>(engines.size());
    if (N == 0) return 0;
    const double dt = tf / (N - 1);
    const int k = std::clamp(static_cast<int>(std::round(std::clamp(t, 0.0, tf) / dt)), 0, N - 1);
    return engines[static_cast<std::size_t>(k)];
}

ScvxSolution ScvxFlip::initial_guess(const ScvxSpec& sp) const {
    const int N = cfg_.nodes;
    ScvxSolution g;
    const double dh = std::fabs(sp.rf[2] - sp.r0[2]);
    const double dhor = std::hypot(sp.rf[0] - sp.r0[0], sp.rf[1] - sp.r0[1]);
    double tf = 2.2 * dh / std::max(std::fabs(sp.v0[2]), 8.0);
    tf = std::max(tf, std::sqrt(4.0 * dhor / 2.5));
    tf = std::clamp(tf, 6.0, 40.0);
    g.tf = tf;
    const double mdot = sp.m0 * earth::kG0 / (vp_.isp * earth::kG0);
    for (int k = 0; k < N; ++k) {
        const double s = static_cast<double>(k) / (N - 1);
        const double h00 = 2 * s * s * s - 3 * s * s + 1, h10 = s * s * s - 2 * s * s + s;
        const double h01 = -2 * s * s * s + 3 * s * s, h11 = s * s * s - s * s;
        const double d00 = (6 * s * s - 6 * s) / tf, d10 = 3 * s * s - 4 * s + 1, d01 = (-6 * s * s + 6 * s) / tf, d11 = 3 * s * s - 2 * s;
        const double a00 = (12 * s - 6) / (tf * tf), a10 = (6 * s - 4) / tf, a01 = (-12 * s + 6) / (tf * tf), a11 = (6 * s - 2) / tf;
        const Vec3 r = sp.r0 * h00 + sp.v0 * (h10 * tf) + sp.rf * h01 + sp.vf * (h11 * tf);
        const Vec3 v = sp.r0 * d00 + sp.v0 * d10 + sp.rf * d01 + sp.vf * d11;
        const Vec3 a = sp.r0 * a00 + sp.v0 * a10 + sp.rf * a01 + sp.vf * a11;
        const double m = sp.m0 - mdot * s * tf;
        Vec3 u = (a - vec3(0.0, 0.0, earth::kG0)) * m;
        if (u[2] > -0.3 * norm(u)) u[2] = -0.3 * norm(u) - 1.0;
        g.r.push_back(r);
        g.v.push_back(v);
        g.u.push_back(u);
        g.m.push_back(m);
    }
    if (sp.pin_initial_dir) g.u[0] = sp.thrust_dir0 * norm(g.u[0]);
    if (sp.pin_final_dir) g.u[static_cast<std::size_t>(N - 1)] = sp.thrust_dir_f * norm(g.u[static_cast<std::size_t>(N - 1)]);
    return g;
}

ScvxSolution ScvxFlip::resample(const ScvxSolution& s, double elapsed, const ScvxSpec& sp) const {
    const int N = cfg_.nodes;
    ScvxSolution g;
    g.tf = std::max(s.tf - elapsed, 1.5);
    for (int k = 0; k < N; ++k) {
        const double t = elapsed + g.tf * k / (N - 1);
        Vec3 r, v, u;
        double m;
        s.sample(t, r, v, u, m);
        g.r.push_back(r);
        g.v.push_back(v);
        g.u.push_back(u);
        g.m.push_back(m);
    }
    g.r[0] = sp.r0;
    g.v[0] = sp.v0;
    g.m[0] = sp.m0;
    return g;
}

ScvxSolution ScvxFlip::solve(const ScvxSpec& sp, const ScvxSolution* warm, int max_it, int qp_max_iter) const {
    const auto t0 = std::chrono::steady_clock::now();
    const int N = cfg_.nodes;
    const auto uN = static_cast<std::size_t>(N);
    if (max_it < 0) max_it = cfg_.max_iterations;
    const ScvxSolution start = (warm && warm->r.size() == uN) ? *warm : initial_guess(sp);
    Model md{kTu / vp_.isp, 0.5 * sp.rho * cfg_.cda * kLu / kMu};

    Traj ref;
    ref.s = start.tf / kTu;
    for (int k = 0; k < N; ++k) {
        const auto uk = static_cast<std::size_t>(k);
        Vec7 x;
        for (int i = 0; i < 3; ++i) { x[i] = start.r[uk][i] / kLu; x[3 + i] = start.v[uk][i] / kVu; }
        x[6] = start.m[uk] / kMu;
        ref.x.push_back(x);
        ref.u.push_back(start.u[uk] * (1.0 / kFu));
    }

    auto schedule = [&](const Traj& t) {
        std::vector<int> e(uN, 1);
        if (!sp.catch_mode || sp.engines_now <= 1) return e;
        if (sp.engines_now == 2) {
            const int k1 = std::min(3, N - 1);
            for (int k = 0; k < k1; ++k) e[static_cast<std::size_t>(k)] = 2;
            return e;
        }
        // Physically feasible 3 -> 2 -> 1 engine schedule over the 25-node horizon:
        // 3 engines flip & arrest 60 -> 18 m/s (~2.5-3.5 s), 2 engines translate (~2.5 s), 1 engine settles.
        const double dt_node = (t.s * kTu) / std::max(N - 1, 1);
        int k_to_2 = std::clamp(static_cast<int>(std::round(2.8 / std::max(dt_node, 0.2))), 2, 5);
        int k_to_1 = std::clamp(k_to_2 + static_cast<int>(std::round(2.5 / std::max(dt_node, 0.2))), k_to_2 + 2, 9);
        for (int k = 0; k < N; ++k) {
            const auto uk = static_cast<std::size_t>(k);
            if (k < k_to_2) e[uk] = 3;
            else if (k < k_to_1) e[uk] = 2;
            else e[uk] = 1;
        }
        return e;
    };

    auto lin_extras = [&](const Traj& t, double& smooth) {
        smooth = 0.0;
        for (int k = 0; k + 1 < N; ++k) {
            const Vec3 du = t.u[static_cast<std::size_t>(k + 1)] - t.u[static_cast<std::size_t>(k)];
            smooth += dot(du, du);
        }
        if (sp.catch_mode) {
            // Overdamped lateral corridor centering pulls Starship smoothly onto the vertical
            // catch axis above h = 350 m without horizontal overshoot.
            for (int k = 1; k < N; ++k) {
                const auto uk = static_cast<std::size_t>(k);
                const double dx = t.x[uk][0] - sp.rf[0] / kLu;
                const double dy = t.x[uk][1] - sp.rf[1] / kLu;
                const double vx = t.x[uk][3];
                const double vy = t.x[uk][4];
                smooth += 18.0 * (dx * dx + dy * dy) + 26.0 * (vx * vx + vy * vy);
            }
        } else {
            // Offshore divert: damp horizontal speed over the terminal half for a vertical splashdown.
            for (int k = N / 2; k < N; ++k) {
                const auto uk = static_cast<std::size_t>(k);
                const double dx = t.x[uk][0] - sp.rf[0] / kLu;
                const double dy = t.x[uk][1] - sp.rf[1] / kLu;
                const double vx = t.x[uk][3];
                const double vy = t.x[uk][4];
                smooth += 8.0 * (dx * dx + dy * dy) + 16.0 * (vx * vx + vy * vy);
            }
        }
    };
    auto keepout_violation = [&](const Traj& t) {
        double v = 0.0;
        if (!sp.catch_mode) return v;
        for (int k = 0; k < N; ++k) {
            const auto uk = static_cast<std::size_t>(k);
            const double hk = -t.x[uk][2] * kLu;
            if (hk > 240.0) continue;   // 146 m tower + 94 m vertical clearance margin
            const double un = norm(t.u[uk]);
            const double ux = un > 1e-9 ? t.u[uk][0] / un : 0.0;
            const double rx = t.x[uk][0] * kLu;
            const double nose = rx + (cfg_.length - sp.x_cg) * ux, tail = rx - sp.x_cg * ux;
            v += std::max(0.0, cfg_.x_keepout - std::min(rx, std::min(nose, tail))) / kLu;
        }
        return v;
    };
    auto nl_cost = [&](const Traj& t, const Disc& d) {
        double vc = 0.0, sm;
        for (const auto& df : d.defect) for (int i = 0; i < NX; ++i) vc += std::fabs(df[i]);
        lin_extras(t, sm);
        return -cfg_.w_mass * t.x[uN - 1][6] + cfg_.w_time * t.s + cfg_.w_vc * vc + cfg_.w_smooth * sm +
               cfg_.w_keepout * keepout_violation(t);
    };

    std::vector<int> eng = schedule(ref);
    // Project initial guess thrust magnitudes into the engine throttle envelope so iter 0 starts well-scaled.
    const double Fmax_init = vp_.thrust_max / kFu;
    for (int k = 0; k < N; ++k) {
        const auto uk = static_cast<std::size_t>(k);
        const double tmin_k = eng[uk] * cfg_.throttle_lo * Fmax_init;
        const double tmax_k = eng[uk] * cfg_.throttle_hi * Fmax_init;
        const double un = norm(ref.u[uk]);
        if (un > 1e-6) {
            const double uc = std::clamp(un, tmin_k, tmax_k);
            ref.u[uk] = ref.u[uk] * (uc / un);
        }
    }
    Disc dref;
    discretize(ref, md, dref);
    double J_ref = nl_cost(ref, dref);
    double w_tr = cfg_.w_tr_init;
    ScvxSolution out;
    int qp_total = 0;
    double kp = 0, kd = 0;
    bool converged = false;
    int it = 0;
    std::vector<double> qp_x_warm, qp_y_warm;

    const double Fmax = vp_.thrust_max / kFu;
    Vec3 dir0 = sp.thrust_dir0;
    if (sp.pin_initial_dir) {
        const double dn = norm(dir0);
        dir0 = dn > 1e-6 ? dir0 * (1.0 / dn) : vec3(0.0, 0.0, -1.0);
        // Keep the pinned initial direction inside the upper hemisphere (< 82 deg tilt) so the cone stays feasible.
        const double max_tilt0 = 82.0 * kDeg2Rad;
        if (tilt_of(dir0) > max_tilt0) {
            const double dh = std::hypot(dir0[0], dir0[1]);
            const double sh = std::sin(max_tilt0) / std::max(dh, 1e-6);
            dir0 = vec3(dir0[0] * sh, dir0[1] * sh, -std::cos(max_tilt0));
        }
    }
    const double tilt0 = sp.pin_initial_dir ? tilt_of(dir0) : 0.0;
    const double cone0 = std::clamp(tilt0 + 3.0 * kDeg2Rad, cfg_.cone_flip_deg * kDeg2Rad, 86.0 * kDeg2Rad);
    const double dhor0 = std::hypot(sp.rf[0] - sp.r0[0], sp.rf[1] - sp.r0[1]);
    auto cone_at = [&](double tau) {
        if (sp.catch_mode && sp.engines_now <= 1) {
            const double cf = std::clamp(11.0 + 0.08 * dhor0, 11.0, 20.0) * kDeg2Rad;
            const double ce = 3.0 * kDeg2Rad;
            return cf + (ce - cf) * tau;
        }
        if (!sp.catch_mode) {
            const double cf = 24.0 * kDeg2Rad, ce = 4.0 * kDeg2Rad;
            return cf + (ce - cf) * tau;
        }
        const double cf = cfg_.cone_flip_deg * kDeg2Rad, ce = cfg_.cone_final_deg * kDeg2Rad;
        if (tau < 0.15) return cone0 + (cf - cone0) * tau / 0.15;
        if (tau < 0.4) return cf;
        return cf + (ce - cf) * (tau - 0.4) / 0.6;
    };

    for (it = 0; it < max_it; ++it) {
        const int n = N * NB + 1;
        const int isg = N * NB;
        auto ix = [&](int k, int off) { return k * NB + off; };
        qp::Problem P;
        P.n = n;
        P.q.assign(static_cast<std::size_t>(n), 0.0);
        std::vector<qp::Triplet> At;
        std::vector<double> lo, hi;
        auto row = [&](double l, double u) { lo.push_back(l); hi.push_back(u); return static_cast<int>(lo.size()) - 1; };
        auto put = [&](int r, int c, double v) { if (v != 0.0) At.push_back({r, c, v}); };

        // Trust-region penalty (PTR form, weight w_tr ~ 1/Delta^2) and FOH smoothing.
        for (int k = 0; k < N; ++k) {
            const auto uk = static_cast<std::size_t>(k);
            for (int i = 0; i < NX; ++i) {
                double wx = w_tr;
                double qx = -w_tr * ref.x[uk][i];
                if (sp.catch_mode && k > 0) {
                    if (i == 0 || i == 1) {
                        const double wl = 2.0 * cfg_.w_smooth * 18.0;
                        wx += wl;
                        qx -= wl * (sp.rf[i] / kLu);
                    } else if (i == 3 || i == 4) {
                        wx += 2.0 * cfg_.w_smooth * 26.0;
                    }
                } else if (!sp.catch_mode && k >= N / 2) {
                    if (i == 0 || i == 1) {
                        const double wl = 2.0 * cfg_.w_smooth * 8.0;
                        wx += wl;
                        qx -= wl * (sp.rf[i] / kLu);
                    } else if (i == 3 || i == 4) {
                        wx += 2.0 * cfg_.w_smooth * 16.0;
                    }
                }
                P.P_upper.push_back({ix(k, OX + i), ix(k, OX + i), wx});
                P.q[static_cast<std::size_t>(ix(k, OX + i))] += qx;
            }
            for (int i = 0; i < NU; ++i) {
                double ws = 0.0;
                if (k > 0) ws += cfg_.w_smooth;
                if (k < N - 1) ws += cfg_.w_smooth;
                P.P_upper.push_back({ix(k, OU + i), ix(k, OU + i), w_tr + 2.0 * ws});
                P.q[static_cast<std::size_t>(ix(k, OU + i))] -= w_tr * ref.u[uk][i];
                if (k < N - 1) P.P_upper.push_back({ix(k, OU + i), ix(k + 1, OU + i), -2.0 * cfg_.w_smooth});
            }
            if (k < N - 1)
                for (int i = 0; i < NX; ++i) {
                    P.q[static_cast<std::size_t>(ix(k, OVP + i))] += cfg_.w_vc;
                    P.q[static_cast<std::size_t>(ix(k, OVM + i))] += cfg_.w_vc;
                }
            P.q[static_cast<std::size_t>(ix(k, OSK))] += cfg_.w_keepout;
        }
        P.P_upper.push_back({isg, isg, w_tr});
        P.q[static_cast<std::size_t>(isg)] += cfg_.w_time - w_tr * ref.s;
        P.q[static_cast<std::size_t>(ix(N - 1, OX + 6))] -= cfg_.w_mass;

        // Boundary conditions.
        Vec7 x0;
        for (int i = 0; i < 3; ++i) { x0[i] = sp.r0[i] / kLu; x0[3 + i] = sp.v0[i] / kVu; }
        x0[6] = sp.m0 / kMu;
        for (int i = 0; i < NX; ++i) { const int r = row(x0[i], x0[i]); put(r, ix(0, OX + i), 1.0); }
        for (int i = 0; i < 3; ++i) {
            int r = row(sp.rf[i] / kLu, sp.rf[i] / kLu);
            put(r, ix(N - 1, OX + i), 1.0);
            r = row(sp.vf[i] / kVu, sp.vf[i] / kVu);
            put(r, ix(N - 1, OX + 3 + i), 1.0);
        }
        // Linearized FOH dynamics with virtual control.
        for (int k = 0; k < N - 1; ++k) {
            const auto uk = static_cast<std::size_t>(k);
            for (int i = 0; i < NX; ++i) {
                const int r = row(-dref.z[uk][i], -dref.z[uk][i]);
                for (int j = 0; j < NX; ++j) put(r, ix(k, OX + j), dref.A[uk](i, j));
                for (int j = 0; j < NU; ++j) {
                    put(r, ix(k, OU + j), dref.Bm[uk](i, j));
                    put(r, ix(k + 1, OU + j), dref.Bp[uk](i, j));
                }
                put(r, ix(k + 1, OX + i), -1.0);
                put(r, ix(k, OVP + i), 1.0);
                put(r, ix(k, OVM + i), -1.0);
                put(r, isg, dref.S[uk][i]);
            }
        }
        const double dt_node = ref.s * kTu / (N - 1);
        for (int k = 0; k < N; ++k) {
            const auto uk = static_cast<std::size_t>(k);
            const double ne = eng[uk];
            const double tmin = ne * cfg_.throttle_lo * Fmax, tmax = ne * cfg_.throttle_hi * Fmax;
            const double un = norm(ref.u[uk]);
            const Vec3 uh = un > 1e-6 ? ref.u[uk] * (1.0 / un) : vec3(0.0, 0.0, -1.0);
            int r = row(tmin, qp::kInf);
            for (int j = 0; j < 3; ++j) put(r, ix(k, OU + j), uh[j]);
            Vec3 e1, e2;
            basis(uh, e1, e2);
            r = row(-qp::kInf, tmax);
            for (int j = 0; j < 3; ++j) put(r, ix(k, OU + j), uh[j]);
            const double cb = std::cos(20.0 * kDeg2Rad), sb = std::sin(20.0 * kDeg2Rad);
            for (int q = 0; q < 8; ++q) {
                const double ph = q * 0.7853981633974483;
                const Vec3 dj = uh * cb + (e1 * std::cos(ph) + e2 * std::sin(ph)) * sb;
                r = row(-qp::kInf, tmax);
                for (int j = 0; j < 3; ++j) put(r, ix(k, OU + j), dj[j]);
            }
            const double th = cone_at(static_cast<double>(k) / (N - 1));
            const double tn = std::tan(th);
            for (int q = 0; q < 8; ++q) {
                const double ph = q * 0.7853981633974483;
                r = row(-qp::kInf, 0.0);
                put(r, ix(k, OU + 0), std::cos(ph));
                put(r, ix(k, OU + 1), std::sin(ph));
                put(r, ix(k, OU + 2), tn);
            }
            if (k < N - 1) {
                // Lateral thrust slew matched to real 6-DOF attitude bandwidth so the ship never
                // overshoots during thrust-vector reversals; vertical axis tracks throttle lag.
                const double rate_xy = (eng[uk] >= 3 ? 0.40 : (eng[uk] == 2 ? 0.22 : 0.16));
                const double slew_xy = rate_xy * ne * Fmax * dt_node;
                const double slew_z = 1.8 * ne * Fmax * dt_node;
                for (int j = 0; j < 3; ++j) {
                    const double sl = (j < 2) ? slew_xy : slew_z;
                    r = row(-sl, sl);
                    put(r, ix(k + 1, OU + j), 1.0);
                    put(r, ix(k, OU + j), -1.0);
                }
            }
            if (sp.catch_mode) {
                // Tower keep-out half-space on CG, nose and tail below h = 240 m (146 m tower + 94 m margin).
                const double hk = -ref.x[uk][2] * kLu;
                if (hk <= 240.0) {
                    const double xko = cfg_.x_keepout / kLu;
                    r = row(xko, qp::kInf);
                    put(r, ix(k, OX + 0), 1.0);
                    put(r, ix(k, OSK), 1.0);
                    const double ux = uh[0];
                    Vec3 grad = vec3(1.0, 0.0, 0.0) - uh * ux;
                    grad = grad * (1.0 / std::max(un, 1e-6));
                    for (double arm : {(cfg_.length - sp.x_cg) / kLu, -sp.x_cg / kLu}) {
                        r = row(xko - arm * ux + arm * dot(grad, ref.u[uk]), qp::kInf);
                        put(r, ix(k, OX + 0), 1.0);
                        for (int j = 0; j < 3; ++j) put(r, ix(k, OU + j), arm * grad[j]);
                        put(r, ix(k, OSK), 1.0);
                    }
                }
                // No undershoot below the catch altitude (z down).
                if (k < N - 1) { r = row(-qp::kInf, sp.rf[2] / kLu); put(r, ix(k, OX + 2), 1.0); }
            } else {
                // Keep offshore divert strictly above sea level until terminal node.
                if (k < N - 1) { r = row(-qp::kInf, sp.rf[2] / kLu); put(r, ix(k, OX + 2), 1.0); }
            }
            // Bound 1-engine tail-first sink rate (monotone descent through the 350 m catch gate,
            // bounded below 20 m/s so aerodynamic overturning moments stay inside single-Raptor TVC margin).
            if (eng[uk] == 1 && k > 0) {
                const double vz_lo = (sp.catch_mode && -sp.r0[2] > 280.0 && k < N - 6) ? (9.0 / kVu) : 0.0;
                r = row(vz_lo, 20.0 / kVu);
                put(r, ix(k, OX + 5), 1.0);
            }
            r = row(0.0, qp::kInf);
            put(r, ix(k, OSK), 1.0);
            for (int i = 0; i < NX; ++i) {
                const double ub = (k < N - 1) ? qp::kInf : 0.0;
                r = row(0.0, ub);
                put(r, ix(k, OVP + i), 1.0);
                r = row(0.0, ub);
                put(r, ix(k, OVM + i), 1.0);
            }
        }
        {
            Vec3 e1, e2;
            if (sp.pin_initial_dir) {
                basis(dir0, e1, e2);
                for (const Vec3& e : {e1, e2}) {
                    const int r = row(0.0, 0.0);
                    for (int j = 0; j < 3; ++j) put(r, ix(0, OU + j), e[j]);
                }
            }
            if (sp.pin_final_dir) {
                basis(sp.thrust_dir_f, e1, e2);
                for (const Vec3& e : {e1, e2}) {
                    const int r = row(0.0, 0.0);
                    for (int j = 0; j < 3; ++j) put(r, ix(N - 1, OU + j), e[j]);
                }
            }
            int r = row(1.0 / kTu, 45.0 / kTu);
            put(r, isg, 1.0);
            r = row(sp.m_min / kMu, qp::kInf);
            put(r, ix(N - 1, OX + 6), 1.0);
        }
        P.A = qp::CsrMatrix::from_triplets(static_cast<int>(lo.size()), n, std::move(At));
        P.l = std::move(lo);
        P.u = std::move(hi);

        qp::Settings qs;
        qs.eps_abs = cfg_.qp_eps;
        qs.eps_rel = cfg_.qp_eps;
        qs.max_iter = (qp_max_iter > 0) ? qp_max_iter : cfg_.qp_max_iter;
        qs.polish = (it == max_it - 1);
        const std::vector<double>* xw = (qp_x_warm.size() == static_cast<std::size_t>(n)) ? &qp_x_warm : nullptr;
        const std::vector<double>* yw = (qp_y_warm.size() == P.l.size()) ? &qp_y_warm : nullptr;
        const qp::Result R = qp::solve(P, qs, xw, yw);
        qp_total += R.iterations;
        kp = R.prim_res;
        kd = R.dual_res;
        if (R.status == qp::Status::NumericalError || R.x.empty()) break;
        qp_x_warm = R.x;
        qp_y_warm = R.y;

        Traj nw;
        nw.s = R.x[static_cast<std::size_t>(isg)];
        double vc_lin = 0.0, sk = 0.0, step = std::fabs(nw.s - ref.s);
        for (int k = 0; k < N; ++k) {
            const auto uk = static_cast<std::size_t>(k);
            Vec7 x;
            Vec3 u;
            for (int i = 0; i < NX; ++i) x[i] = R.x[static_cast<std::size_t>(ix(k, OX + i))];
            for (int i = 0; i < NU; ++i) u[i] = R.x[static_cast<std::size_t>(ix(k, OU + i))];
            nw.x.push_back(x);
            nw.u.push_back(u);
            if (k < N - 1)
                for (int i = 0; i < NX; ++i)
                    vc_lin += R.x[static_cast<std::size_t>(ix(k, OVP + i))] + R.x[static_cast<std::size_t>(ix(k, OVM + i))];
            sk += R.x[static_cast<std::size_t>(ix(k, OSK))];
            step = std::max(step, max_abs(x - ref.x[uk]));
            step = std::max(step, max_abs(u - ref.u[uk]));
        }
        double sm;
        lin_extras(nw, sm);
        const double L_new = -cfg_.w_mass * nw.x[uN - 1][6] + cfg_.w_time * nw.s + cfg_.w_vc * vc_lin +
                             cfg_.w_smooth * sm + cfg_.w_keepout * sk;
        Disc dnew;
        discretize(nw, md, dnew);
        const double J_new = nl_cost(nw, dnew);
        const double pred = J_ref - L_new, act = J_ref - J_new;
        double vc_new = 0.0;
        for (const auto& df : dnew.defect) for (int i = 0; i < NX; ++i) vc_new += std::fabs(df[i]);
        // Always accept iteration 0 to project the heuristic initial guess onto the physical constraint set.
        if (it == 0) {
            ref = nw;
            dref = dnew;
            J_ref = J_new;
            eng = schedule(ref);
            continue;
        }
        if (pred <= 1e-7 * std::max(1.0, std::fabs(J_ref))) {
            if (vc_new < 5e-3) {
                if (act >= -1e-6) { ref = nw; dref = dnew; J_ref = J_new; }
                converged = true;
                ++it;
                break;
            }
            w_tr = std::min(w_tr * 2.5, cfg_.w_tr_max);
            continue;
        }
        const double ratio = act / pred;
        if (ratio < 0.05) {
            w_tr = std::min(w_tr * 3.0, cfg_.w_tr_max);
        } else {
            ref = nw;
            dref = dnew;
            J_ref = J_new;
            if (it < 4) eng = schedule(ref);
            if (ratio > 0.70) w_tr = std::max(w_tr * 0.5, cfg_.w_tr_min);
            if (step < 5e-3 && vc_new < 1e-3) { converged = true; ++it; break; }
        }
    }

    out.iterations = it;
    out.qp_iterations = qp_total;
    out.converged = converged;
    out.kkt_prim = kp;
    out.kkt_dual = kd;
    out.cost = J_ref;
    out.tf = ref.s * kTu;
    double vc = 0.0, mdp = 0.0, mdv = 0.0;
    for (const auto& df : dref.defect) {
        for (int i = 0; i < NX; ++i) vc += std::fabs(df[i]);
        for (int i = 0; i < 3; ++i) { mdp = std::max(mdp, std::fabs(df[i]) * kLu); mdv = std::max(mdv, std::fabs(df[3 + i]) * kVu); }
    }
    out.vc_l1 = vc;
    out.max_defect = mdp;
    for (int k = 0; k < N; ++k) {
        const auto uk = static_cast<std::size_t>(k);
        out.r.push_back(vec3(ref.x[uk][0], ref.x[uk][1], ref.x[uk][2]) * kLu);
        out.v.push_back(vec3(ref.x[uk][3], ref.x[uk][4], ref.x[uk][5]) * kVu);
        out.m.push_back(ref.x[uk][6] * kMu);
        out.u.push_back(ref.u[uk] * kFu);
    }
    out.engines = schedule(ref);
    out.valid = (mdp < 3.0 && mdv < 1.0 && std::isfinite(out.tf));
    out.solve_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return out;
}

}  // namespace gnc
