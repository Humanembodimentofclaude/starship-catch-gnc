#include "gnc/controller.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

#include "math/geodesy.hpp"

namespace gnc {

AxisLqr Controller::synthesize_1d(double dt, double q_pos, double q_vel, double r_u) {
    Mat<2, 2> A = Mat<2, 2>::identity();
    A(0, 1) = dt;
    Mat<2, 1> B;
    B(0, 0) = 0.5 * dt * dt;
    B(1, 0) = dt;
    Mat<2, 2> Q = Mat<2, 2>::zero();
    Q(0, 0) = q_pos;
    Q(1, 1) = q_vel;
    Mat<1, 1> R;
    R(0, 0) = r_u;
    int it = 0;
    const Mat<2, 2> P = solve_dare<2, 1>(A, B, Q, R, &it);
    const Mat<1, 2> K = dlqr_gain<2, 1>(A, B, P, R);
    AxisLqr out;
    out.kp = K(0, 0);
    out.kv = K(0, 1);
    out.residual = dare_residual<2, 1>(A, B, Q, R, P);
    out.iterations = it;
    return out;
}

Controller::Controller(const VehicleParams& vp, ControllerMode mode, double dt)
    : vp_(vp), aero_(vp), mode_(mode), dt_(dt) {
    // Distinct LQR bandwidths with >= 2.3x inner/outer frequency separation (> 35 deg phase margin)
    // matched to actuator authority and the 25 deg/s TVC gimbal rate limit.
    gains_.att_exo = synthesize_1d(dt, 0.25, 0.40, 2.5);
    gains_.att_entry = synthesize_1d(dt, 2.8, 1.5, 1.0);
    gains_.att_belly = synthesize_1d(dt, 3.5, 2.5, 1.0);
    gains_.att_powered = synthesize_1d(dt, 10.0, 4.0, 1.0);
    gains_.pos_xy = synthesize_1d(dt, 0.045, 0.65, 1.0);
    gains_.pos_z = synthesize_1d(dt, 1.0, 2.2, 1.0);
}

void Controller::reset() {
    att_int_ = Vec3::zero();
    pos_int_ = Vec3::zero();
}

Vec3 Controller::attitude_torque(const Quatd& q_est, const Vec3& w_est, const Quatd& q_des, const Vec3& w_des,
                                 const Vec3& inertia, AttitudeRegime regime, double dt, double max_rate,
                                 const Vec3& alpha_max_axis) {
    const Vec3 e_th = attitude_error(q_est, q_des);
    Vec3 alpha_cmd = Vec3::zero();

    auto brake_limit = [&](int i, double w_lin) {
        const double am = std::max(alpha_max_axis[i], 1e-4);
        const double w_brk = std::sqrt(2.0 * 0.40 * am * std::fabs(e_th[i]));
        const double lim = std::min(max_rate, w_brk + 0.01);
        return std::clamp(w_lin, -lim, lim);
    };

    if (mode_ == ControllerMode::FixedPid) {
        // Fixed un-scheduled PID baseline (deliberately identical across regimes).
        const double kp = 3.2, kd = 2.6, ki = 0.12;
        for (int i = 0; i < 3; ++i) {
            att_int_[i] = std::clamp(att_int_[i] + e_th[i] * dt, -0.35, 0.35);
            const double w_ref = brake_limit(i, w_des[i] + (kp / kd) * e_th[i] + (ki / kd) * att_int_[i]);
            alpha_cmd[i] = kd * (w_ref - w_est[i]);
        }
    } else {
        const AxisLqr* g = &gains_.att_entry;
        if (regime == AttitudeRegime::Exo) g = &gains_.att_exo;
        else if (regime == AttitudeRegime::BellyFlop) g = &gains_.att_belly;
        else if (regime == AttitudeRegime::Powered) g = &gains_.att_powered;

        // Integral trim only in powered regime to reject asymmetric aero / CG-offset residuals.
        const double ki = (regime == AttitudeRegime::Powered) ? 0.25 : 0.0;
        for (int i = 0; i < 3; ++i) {
            // Roll axis in powered flight has ~50x less torque authority than pitch/yaw TVC; use gentle roll gain.
            const AxisLqr& gi = (regime == AttitudeRegime::Powered && i == 0) ? gains_.att_exo : *g;
            const double ki_i = (regime == AttitudeRegime::Powered && i == 0) ? 0.0 : ki;
            if (ki_i > 0.0) att_int_[i] = std::clamp(att_int_[i] + e_th[i] * dt, -0.20, 0.20);
            else att_int_[i] = 0.0;
            const double w_ref = brake_limit(i, w_des[i] + (gi.kp / gi.kv) * e_th[i] + (ki_i / gi.kv) * att_int_[i]);
            alpha_cmd[i] = gi.kv * (w_ref - w_est[i]);
        }
    }

    const Vec3 Iw = vec3(inertia[0] * w_est[0], inertia[1] * w_est[1], inertia[2] * w_est[2]);
    return vec3(inertia[0] * alpha_cmd[0], inertia[1] * alpha_cmd[1], inertia[2] * alpha_cmd[2]) + cross(w_est, Iw);
}

Vec3 Controller::translation_thrust(const Vec3& r_est, const Vec3& v_est, const Vec3& r_ref, const Vec3& v_ref,
                                    const Vec3& u_ref, double mass, double dt, bool use_integral, double max_tilt_rad,
                                    double t_min, double t_max) {
    const Vec3 er = r_ref - r_est;
    const Vec3 ev = v_ref - v_est;
    Vec3 da = Vec3::zero();

    if (mode_ == ControllerMode::FixedPid) {
        const double kp = 0.45, kv = 1.15, ki = 0.04;
        for (int i = 0; i < 3; ++i) {
            if (use_integral) pos_int_[i] = std::clamp(pos_int_[i] + er[i] * dt, -15.0, 15.0);
            else pos_int_[i] = 0.0;
            da[i] = kp * er[i] + kv * ev[i] + ki * pos_int_[i];
        }
    } else {
        const double ki_xy = use_integral ? 0.045 : 0.0;
        const double ki_z = use_integral ? 0.18 : 0.0;
        if (use_integral) {
            pos_int_[0] = std::clamp(pos_int_[0] + std::clamp(er[0], -2.0, 2.0) * dt, -28.0, 28.0);
            pos_int_[1] = std::clamp(pos_int_[1] + std::clamp(er[1], -2.0, 2.0) * dt, -28.0, 28.0);
            pos_int_[2] = std::clamp(pos_int_[2] + std::clamp(er[2], -2.0, 2.0) * dt, -8.0, 8.0);
        } else {
            pos_int_ = Vec3::zero();
        }
        da[0] = gains_.pos_xy.kp * er[0] + gains_.pos_xy.kv * ev[0] + ki_xy * pos_int_[0];
        da[1] = gains_.pos_xy.kp * er[1] + gains_.pos_xy.kv * ev[1] + ki_xy * pos_int_[1];
        da[2] = gains_.pos_z.kp * er[2] + gains_.pos_z.kv * ev[2] + ki_z * pos_int_[2];
    }

    // Clamp lateral acceleration correction so wind rejection stays smooth.
    const double dhor = std::hypot(da[0], da[1]);
    if (dhor > 8.0) { da[0] *= 8.0 / dhor; da[1] *= 8.0 / dhor; }
    da[2] = std::clamp(da[2], -12.0, 12.0);

    Vec3 F = u_ref + da * mass;
    // Enforce upward thrust cone relative to -z_NED.
    const double fz_up = std::max(-F[2], 0.25 * t_min);
    const double fhor = std::hypot(F[0], F[1]);
    const double fhor_max = fz_up * std::tan(std::clamp(max_tilt_rad, 0.02, 1.52));
    if (fhor > fhor_max && fhor > 1e-6) {
        const double sc = fhor_max / fhor;
        F[0] *= sc;
        F[1] *= sc;
    }
    F[2] = -fz_up;

    const double fn = norm(F);
    if (fn < t_min && fn > 1e-6) F = F * (t_min / fn);
    else if (fn > t_max) F = F * (t_max / fn);
    return F;
}

AllocOutput Controller::allocate(const AllocInput& in) const {
    AllocOutput out;
    out.cmd.engine_on = in.engine_on;
    int n_eng = 0;
    for (int i = 0; i < 3; ++i) n_eng += in.engine_on[static_cast<std::size_t>(i)] ? 1 : 0;

    // Distribute commanded thrust evenly across active engines.
    std::array<double, 3> Ti{0.0, 0.0, 0.0};
    if (n_eng > 0) {
        const double thr = std::clamp(in.thrust_cmd / (n_eng * vp_.thrust_max), vp_.throttle_min, 1.0);
        for (int i = 0; i < 3; ++i) {
            if (in.engine_on[static_cast<std::size_t>(i)]) {
                out.cmd.throttle[static_cast<std::size_t>(i)] = thr;
                Ti[static_cast<std::size_t>(i)] = thr * vp_.thrust_max;
            }
        }
    }

    // Offset moment from undeflected active engines (0 when symmetric 3-engine, nonzero for 2 or 1).
    Vec3 M_offset = Vec3::zero();
    for (int i = 0; i < 3; ++i) {
        if (Ti[static_cast<std::size_t>(i)] <= 0.0) continue;
        const Vec3& ep = vp_.engines[static_cast<std::size_t>(i)].pos;
        M_offset[1] += ep[2] * Ti[static_cast<std::size_t>(i)];
        M_offset[2] += -ep[1] * Ti[static_cast<std::size_t>(i)];
    }

    // Build 3 x 13 torque effectiveness matrix B: [4 flaps (deg), 3 RCS (norm), 3x2 TVC (rad)].
    constexpr int NU = 13;
    std::array<Vec3, NU> B{};
    std::array<double, NU> u_lo{}, u_hi{}, w_inv{};
    std::array<double, NU> u{};
    u.fill(0.0);

    // Flaps: sensitivity per degree via AeroModel virtual channels.
    const double base_flap = in.fold_flaps ? 15.0 : vp_.flap_nominal_deg;
    const Vec3 tp = aero_.flap_torque_per_deg(in.q_dyn, in.mach, in.alpha, 0, in.flap_eff);
    const Vec3 tr = aero_.flap_torque_per_deg(in.q_dyn, in.mach, in.alpha, 1, in.flap_eff);
    const Vec3 ty = aero_.flap_torque_per_deg(in.q_dyn, in.mach, in.alpha, 2, in.flap_eff);
    const double sp[4] = {0.5, 0.5, -0.5, -0.5};
    const double sr[4] = {0.5, -0.5, 0.5, -0.5};
    const double sy[4] = {0.5, -0.5, -0.5, 0.5};
    // Allow flaps as a secondary low-priority roll backup even when streamlined at 15 deg
    // during high-crosswind single-engine hover (augments cold-gas RCS above 45 kN m).
    const double flap_active = (in.q_dyn > 12.0 && std::sin(in.alpha) > 0.12) ? 1.0 : 0.0;
    const double flap_winv = flap_active * (n_eng > 0 ? (in.fold_flaps ? 0.02 : 0.08) : 1.0);
    for (int i = 0; i < 4; ++i) {
        B[static_cast<std::size_t>(i)] = tp * sp[i] + tr * sr[i] + ty * sy[i];
        u_lo[static_cast<std::size_t>(i)] = vp_.flaps[static_cast<std::size_t>(i)].min_deg - base_flap;
        u_hi[static_cast<std::size_t>(i)] = vp_.flaps[static_cast<std::size_t>(i)].max_deg - base_flap;
        // Scale W^{-1} by (45 deg)^2 so flap utilization is normalized against unit RCS/TVC.
        w_inv[static_cast<std::size_t>(i)] = flap_winv * (45.0 * 45.0);
    }

    // Cold-gas RCS: active below q_dyn = 300 Pa (smooth fade 250..600 Pa), plus roll assist on 1 engine.
    const double rcs_fade = 1.0 - std::clamp((in.q_dyn - 250.0) / 350.0, 0.0, 1.0);
    for (int a = 0; a < 3; ++a) {
        const std::size_t idx = static_cast<std::size_t>(4 + a);
        B[idx] = Vec3::zero();
        B[idx][a] = vp_.rcs_torque_max;
        u_lo[idx] = -1.0;
        u_hi[idx] = 1.0;
        double wi = 0.0;
        if (n_eng == 0) {
            // Primary in vacuum / exo, secondary backup in trans-q_dyn regime.
            wi = (in.q_dyn < vp_.rcs_q_threshold) ? 1.0 : 0.05 * rcs_fade;
        } else if (n_eng == 1 && a == 0) {
            // Single center Raptor cannot decouple roll from yaw; cold-gas RCS holds roll.
            wi = 1.0;
        } else if (n_eng > 0 && a == 0 && in.q_dyn < 500.0) {
            wi = 0.02;
        }
        w_inv[idx] = wi;
    }

    // Active Raptor TVC gimbals: exact torque partials including offset lever arms.
    // On single-engine hover (n_eng == 1), decouple TVC from the roll row so roll errors
    // never hijack yaw gimbal authority; cold-gas RCS carries roll cleanly.
    const double gmax = vp_.gimbal_max_deg * kDeg2Rad;
    for (int i = 0; i < 3; ++i) {
        const std::size_t iy = static_cast<std::size_t>(7 + 2 * i);
        const std::size_t iz = static_cast<std::size_t>(7 + 2 * i + 1);
        const double T = Ti[static_cast<std::size_t>(i)];
        const Vec3& ep = vp_.engines[static_cast<std::size_t>(i)].pos;
        const double L = in.x_cg - ep[0];
        const double roll_couple = (n_eng >= 2) ? 1.0 : 0.0;
        B[iy] = vec3(-ep[2] * T * roll_couple, 0.0, -L * T);
        B[iz] = vec3(ep[1] * T * roll_couple, L * T, 0.0);
        u_lo[iy] = u_lo[iz] = -gmax;
        u_hi[iy] = u_hi[iz] = gmax;
        const double wi = (T > 0.0) ? (gmax * gmax * 4.0) : 0.0;
        w_inv[iy] = w_inv[iz] = wi;
    }

    // Redistributed weighted pseudo-inverse: u = W^-1 B^T (B W^-1 B^T + lam I)^-1 M_rem.
    // During aerodynamic entry, bound roll/yaw to 55% flap capacity so pitch stays unsaturated.
    // During powered flight, bound roll demand to 30% differential TVC capacity so pitch/yaw stay primary.
    Vec3 M_target = in.torque_cmd;
    if (n_eng == 0 && flap_active > 0.5 && in.q_dyn >= vp_.rcs_q_threshold) {
        const double mx_max = 0.55 * std::fabs(tr[0]) * 90.0;
        const double mz_max = 0.55 * std::fabs(ty[2]) * 90.0;
        M_target[0] = std::clamp(M_target[0], -mx_max, mx_max);
        M_target[2] = std::clamp(M_target[2], -mz_max, mz_max);
    } else if (n_eng >= 2) {
        const double mx_tvc = 0.25 * n_eng * 1.15 * Ti[0] * gmax;
        M_target[0] = std::clamp(M_target[0], -mx_tvc, mx_tvc);
    } else if (n_eng == 1) {
        const double flap_mx = (flap_active > 0.5) ? std::fabs(tr[0]) * 60.0 : 0.0;
        M_target[0] = std::clamp(M_target[0], -(vp_.rcs_torque_max + flap_mx), vp_.rcs_torque_max + flap_mx);
    }

    std::array<bool, NU> free_ch{};
    for (std::size_t j = 0; j < NU; ++j) free_ch[j] = (w_inv[j] > 0.0 && norm(B[j]) > 1e-6);

    Vec3 M_rem = M_target - M_offset;
    for (int pass = 0; pass < 4; ++pass) {
        Mat3 S = Mat3::zero();
        double trace_s = 0.0;
        for (std::size_t j = 0; j < NU; ++j) {
            if (!free_ch[j]) continue;
            const double wi = w_inv[j];
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c) S(r, c) += wi * B[j][r] * B[j][c];
        }
        trace_s = S(0, 0) + S(1, 1) + S(2, 2);
        if (trace_s < 1e-12) break;
        const double lam = std::max(1e-6 * trace_s, 1.0);
        for (int r = 0; r < 3; ++r) S(r, r) += lam;

        bool ok = false;
        const Mat3 Sinv = inverse(S, &ok);
        if (!ok) break;
        const Vec3 v = Sinv * M_rem;

        bool any_sat = false;
        std::array<double, NU> du{};
        du.fill(0.0);
        for (std::size_t j = 0; j < NU; ++j) {
            if (!free_ch[j]) continue;
            du[j] = w_inv[j] * dot(B[j], v);
            const double cand = u[j] + du[j];
            if (cand < u_lo[j] || cand > u_hi[j]) {
                const double clamped = std::clamp(cand, u_lo[j], u_hi[j]);
                M_rem -= B[j] * (clamped - u[j]);
                u[j] = clamped;
                free_ch[j] = false;
                any_sat = true;
            }
        }
        if (!any_sat) {
            for (std::size_t j = 0; j < NU; ++j) {
                if (!free_ch[j]) continue;
                u[j] += du[j];
                M_rem -= B[j] * du[j];
            }
            break;
        }
    }

    // Unpack commands and compute achieved torque shares.
    Vec3 m_flap = Vec3::zero(), m_rcs = Vec3::zero(), m_tvc = M_offset;
    for (int i = 0; i < 4; ++i) {
        const std::size_t ui = static_cast<std::size_t>(i);
        out.cmd.flap_deg[ui] = std::clamp(base_flap + u[ui], vp_.flaps[ui].min_deg, vp_.flaps[ui].max_deg);
        m_flap += B[ui] * u[ui];
    }
    for (int a = 0; a < 3; ++a) {
        const std::size_t idx = static_cast<std::size_t>(4 + a);
        out.cmd.rcs_torque[a] = u[idx] * vp_.rcs_torque_max;
        m_rcs += B[idx] * u[idx];
    }
    for (int i = 0; i < 3; ++i) {
        const std::size_t ui = static_cast<std::size_t>(i);
        const std::size_t iy = static_cast<std::size_t>(7 + 2 * i);
        const std::size_t iz = static_cast<std::size_t>(7 + 2 * i + 1);
        out.cmd.gimbal_y[ui] = std::clamp(std::atan(u[iy]), -gmax, gmax);
        out.cmd.gimbal_z[ui] = std::clamp(std::atan(u[iz]), -gmax, gmax);
        m_tvc += B[iy] * u[iy] + B[iz] * u[iz];
    }
    out.torque_achieved = m_flap + m_rcs + m_tvc;
    const double tot = norm(m_flap) + norm(m_rcs) + norm(m_tvc) + 1e-9;
    out.flap_share = norm(m_flap) / tot;
    out.rcs_share = norm(m_rcs) / tot;
    out.tvc_share = norm(m_tvc) / tot;
    return out;
}

Quatd Controller::attitude_from_thrust(const Vec3& thrust_dir_ned, const Vec3& y_hint_ned) {
    const Vec3 x = normalized(thrust_dir_ned);
    Vec3 y = y_hint_ned - x * dot(y_hint_ned, x);
    if (norm(y) < 1e-6) {
        const Vec3 alt = std::fabs(x[2]) < 0.9 ? vec3(0.0, 0.0, 1.0) : vec3(1.0, 0.0, 0.0);
        y = cross(alt, x);
    }
    y = normalized(y);
    const Vec3 z = cross(x, y);
    Mat3 R;
    for (int i = 0; i < 3; ++i) { R(i, 0) = x[i]; R(i, 1) = y[i]; R(i, 2) = z[i]; }
    return quat_from_dcm(R);
}

Quatd Controller::attitude_from_aero(const Vec3& v_air_ned, const Vec3& up_ned, double alpha, double bank) {
    const Vec3 vh = normalized(v_air_ned);
    // Lift plane reference: vertical up projected orthogonal to velocity, then rolled by bank (+ right).
    Vec3 u_perp = up_ned - vh * dot(up_ned, vh);
    if (norm(u_perp) < 1e-6) u_perp = vec3(1.0, 0.0, 0.0) - vh * vh[0];
    u_perp = normalized(u_perp);
    const Vec3 right = normalized(cross(vh, u_perp));
    const Vec3 lift_dir = u_perp * std::cos(bank) + right * std::sin(bank);
    // Body +x_B is pitched above velocity by alpha toward lift_dir; belly +z_B opposes lift_dir.
    const Vec3 xb = vh * std::cos(alpha) + lift_dir * std::sin(alpha);
    const Vec3 zb = vh * std::sin(alpha) - lift_dir * std::cos(alpha);
    return quat_from_xz(xb, zb);
}

Quatd Controller::attitude_from_bellyflop(const Vec3& v_air_ned, const Vec3& nose_h_ned, double alpha) {
    const Vec3 vh = normalized(v_air_ned);
    Vec3 nh = vec3(nose_h_ned[0], nose_h_ned[1], 0.0);
    if (norm(nh) < 1e-6) nh = vec3(1.0, 0.0, 0.0);
    nh = normalized(nh);
    // Construct lift direction perpendicular to v_air_ned in the plane spanned by (v_air, nh).
    Vec3 lift_dir = nh - vh * dot(nh, vh);
    if (norm(lift_dir) < 1e-6) lift_dir = vec3(1.0, 0.0, 0.0) - vh * vh[0];
    lift_dir = normalized(lift_dir);
    const Vec3 xb = vh * std::cos(alpha) + lift_dir * std::sin(alpha);
    const Vec3 zb = vh * std::sin(alpha) - lift_dir * std::cos(alpha);
    return quat_from_xz(xb, zb);
}

}  // namespace gnc
