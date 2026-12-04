#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <vector>

#include "gnc/controller.hpp"
#include "gnc/es_ekf.hpp"
#include "gnc/scvx_flip.hpp"
#include "math/autodiff.hpp"
#include "math/geodesy.hpp"
#include "math/linalg.hpp"
#include "math/qp_solver.hpp"
#include "math/quat.hpp"
#include "physics/aero_thermal.hpp"
#include "physics/dynamics.hpp"
#include "sensors/sensor_suite.hpp"
#include "sim/simulation.hpp"

using namespace gnc;

namespace {

int g_pass = 0;
int g_fail = 0;

void check(bool cond, const char* name, double val = 0.0, double bound = 0.0) {
    if (cond) {
        ++g_pass;
        std::printf("[PASS] %-56s (val=%.6g, lim=%.6g)\n", name, val, bound);
    } else {
        ++g_fail;
        std::printf("[FAIL] %-56s (val=%.6g, lim=%.6g)\n", name, val, bound);
    }
    std::fflush(stdout);
}

// 1. Forward-mode autodiff vs. central finite differences + ADMM QP KKT residuals + DARE residual.
void test_math_autodiff_qp() {
    std::printf("\n--- Math, Autodiff, DARE & ADMM QP ---\n");
    using D4 = Dual<double, 4>;
    auto f_eval = [](auto x0, auto x1, auto x2, auto x3) {
        using std::sin, std::cos, std::exp, std::sqrt, std::atan2, std::log;
        return sin(x0 * x1) * exp(-0.2 * x2) + sqrt(x1 * x1 + x3 * x3 + 1.0) * cos(x3) +
               atan2(x0 + 1.5, x2 + 2.0) + log(x0 * x0 + x2 * x2 + 2.0);
    };
    const double p[4] = {0.73, -1.12, 0.48, 0.91};
    const D4 r = f_eval(D4::variable(p[0], 0), D4::variable(p[1], 1), D4::variable(p[2], 2), D4::variable(p[3], 3));
    double max_err = 0.0;
    const double h = 1e-4;
    for (int i = 0; i < 4; ++i) {
        auto eval_at = [&](double delta) {
            double q[4] = {p[0], p[1], p[2], p[3]};
            q[i] += delta;
            return f_eval(q[0], q[1], q[2], q[3]);
        };
        // 4th-order central difference (truncation O(h^4) ~ 1e-16, roundoff ~ 1e-12).
        const double fd = (eval_at(-2.0 * h) - 8.0 * eval_at(-h) + 8.0 * eval_at(h) - eval_at(2.0 * h)) / (12.0 * h);
        max_err = std::max(max_err, std::fabs(r.d[static_cast<std::size_t>(i)] - fd));
    }
    check(max_err < 1e-11, "Dual<double,4> exactness vs central FD", max_err, 1e-11);

    // Constrained double-integrator trajectory QP (16 nodes, box control + half-space keep-out).
    constexpr int N = 16;
    constexpr int NV = 3 * N;  // [x_k, v_k, u_k]
    qp::Problem prob;
    prob.n = NV;
    prob.q.assign(NV, 0.0);
    std::vector<qp::Triplet> At;
    std::vector<double> l, u;
    auto add_row = [&](double lo, double hi) { l.push_back(lo); u.push_back(hi); return static_cast<int>(l.size()) - 1; };
    const double dt = 0.5;
    for (int k = 0; k < N; ++k) {
        prob.P_upper.push_back({3 * k + 2, 3 * k + 2, 1.0});
        prob.P_upper.push_back({3 * k + 0, 3 * k + 0, 0.02});
        prob.P_upper.push_back({3 * k + 1, 3 * k + 1, 0.02});
        // Control bounds |u_k| <= 2.5 and keep-out x_k >= -0.2
        int ru = add_row(-2.5, 2.5);
        At.push_back({ru, 3 * k + 2, 1.0});
        int rx = add_row(-0.2, qp::kInf);
        At.push_back({rx, 3 * k + 0, 1.0});
        if (k + 1 < N) {
            int r1 = add_row(0.0, 0.0);
            At.push_back({r1, 3 * (k + 1) + 0, 1.0});
            At.push_back({r1, 3 * k + 0, -1.0});
            At.push_back({r1, 3 * k + 1, -dt});
            At.push_back({r1, 3 * k + 2, -0.5 * dt * dt});
            int r2 = add_row(0.0, 0.0);
            At.push_back({r2, 3 * (k + 1) + 1, 1.0});
            At.push_back({r2, 3 * k + 1, -1.0});
            At.push_back({r2, 3 * k + 2, -dt});
        }
    }
    // Boundary conditions: x0 = 5, v0 = -3 -> xf = 0, vf = 0.
    int b0 = add_row(5.0, 5.0); At.push_back({b0, 0, 1.0});
    int b1 = add_row(-3.0, -3.0); At.push_back({b1, 1, 1.0});
    int bf0 = add_row(0.0, 0.0); At.push_back({bf0, 3 * (N - 1) + 0, 1.0});
    int bf1 = add_row(0.0, 0.0); At.push_back({bf1, 3 * (N - 1) + 1, 1.0});
    prob.A = qp::CsrMatrix::from_triplets(static_cast<int>(l.size()), NV, std::move(At));
    prob.l = std::move(l);
    prob.u = std::move(u);

    qp::Settings qs;
    qs.eps_abs = 1e-10;
    qs.eps_rel = 1e-10;
    qs.max_iter = 6000;
    qs.polish = true;
    qs.polish_iters = 16;
    const qp::Result res = qp::solve(prob, qs);
    double kp = 1.0, kd = 1.0, kc = 1.0;
    qp::kkt_residuals(prob, res.x, res.y, kp, kd, kc);
    check(res.status == qp::Status::Solved && kp < 1e-8 && kd < 1e-8,
          "ADMM QP trajectory KKT primal/dual < 1e-8", std::max(kp, kd), 1e-8);

    // DARE solver residual check across all synthesized controller gain sets.
    Controller ctrl(VehicleParams{}, ControllerMode::DareLqr, 0.005);
    const DareGainSet& gs = ctrl.gains();
    const double max_dare = std::max({gs.att_exo.residual, gs.att_entry.residual, gs.att_belly.residual,
                                      gs.att_powered.residual, gs.pos_xy.residual, gs.pos_z.residual});
    check(max_dare < 1e-12, "Doubling DARE Riccati residual < 1e-12", max_dare, 1e-12);

    // Direct SCvx stand-alone flip convergence test.
    VehicleParams vp;
    ScvxFlip scvx(vp);
    ScvxSpec sp;
    sp.r0 = vec3(24.0, 0.0, -780.0);
    sp.v0 = vec3(0.0, 0.0, 60.0);
    sp.m0 = 122000.0;
    sp.x_cg = mass_properties(vp, 108000.0).x_cg;
    sp.rf = vec3(0.0, 0.0, -(115.0 - (vp.pin_mid()[0] - sp.x_cg)));
    sp.vf = vec3(0.0, 0.0, 0.35);
    sp.thrust_dir0 = vec3(0.95, 0.0, -0.31);
    sp.pin_initial_dir = true;
    sp.engines_now = 3;
    const ScvxSolution sol = scvx.solve(sp, nullptr);
    check(sol.valid && sol.max_defect < 1.0, "SCvx flip trajectory convergence (defect < 1 m)", sol.max_defect, 1.0);
}

// 2. Rotating-Earth geodesy round-trip (< 1e-9 m) & orbital conservation laws in vacuum.
void test_geodesy_and_orbit() {
    std::printf("\n--- Geodesy & Orbital Conservation ---\n");
    const earth::Site sb = earth::starbase_site();
    double max_err = 0.0;
    const std::array<earth::LLA, 5> pts{{
        {25.9972 * earth::kDeg, -97.1571 * earth::kDeg, 115.0},
        {28.5729 * earth::kDeg, -80.6490 * earth::kDeg, 120000.0},
        {0.0, 0.0, 420000.0},
        {-33.8688 * earth::kDeg, 151.2093 * earth::kDeg, 50000.0},
        {45.0 * earth::kDeg, -120.0 * earth::kDeg, 0.0},
    }};
    for (const auto& p : pts) {
        const Vec3 ecef = earth::lla_to_ecef(p);
        const Vec3 ned = sb.ecef_to_ned(ecef);
        const earth::LLA back = sb.ned_to_lla(ned);
        const Vec3 ecef_back = earth::lla_to_ecef(back);
        max_err = std::max(max_err, norm(ecef - ecef_back));
    }
    check(max_err < 1e-9, "Geodesy LLA->ECEF->NED->LLA round-trip < 1e-9 m", max_err, 1e-9);

    // Vacuum J2 rotating-Earth orbit: Jacobi constant & polar angular momentum conservation.
    VehicleParams vp;
    Atmosphere atm;
    atm.density_scale = 0.0;
    Dynamics dyn(vp, sb, atm, nullptr);
    Actuators act(vp);
    RigidState s;
    const double h0 = 350000.0;
    const double r0 = earth::kRadius + h0;
    const double v_circ = std::sqrt(earth::kMu / r0);
    s.p = vec3(0.0, 0.0, -h0);
    const Vec3 rc = s.p - sb.center_ned();
    const Vec3 v_inert = vec3(v_circ * std::cos(35.0 * kDeg2Rad), v_circ * std::sin(35.0 * kDeg2Rad), 0.0);
    s.v = v_inert - cross(sb.omega_ned(), rc);
    s.q = Quatd::identity();
    s.w = Vec3::zero();
    s.m = vp.m_wet;

    const double J0 = dyn.jacobi_constant(s);
    const double Hz0 = dyn.polar_angular_momentum(s);
    Disturbances d;
    for (int i = 0; i < 6000; ++i) dyn.step(0.1, i * 0.1, s, act, d);  // 600 s orbital arc
    const double dJ = std::fabs(dyn.jacobi_constant(s) - J0) / std::fabs(J0);
    const double dHz = std::fabs(dyn.polar_angular_momentum(s) - Hz0) / std::fabs(Hz0);
    check(dJ < 1e-10, "Rotating-Earth J2 Jacobi integral drift < 1e-10", dJ, 1e-10);
    check(dHz < 1e-10, "Rotating-Earth polar angular momentum drift < 1e-10", dHz, 1e-10);
}

// 3. Aero-thermal: US76 sea-level/stratosphere, belly-flop L/D, Sutton-Graves heating & blackout window.
void test_aero_thermal() {
    std::printf("\n--- Aero-Thermal & Plasma Blackout ---\n");
    const AtmoState sl = us76(0.0);
    check(std::fabs(sl.rho - 1.225) < 1e-3 && std::fabs(sl.T - 288.15) < 1e-2,
          "US76 sea-level density & temperature", sl.rho, 1.225);

    VehicleParams vp;
    AeroModel am(vp);
    AeroInput ai;
    ai.rho = 1e-3;
    ai.a_sound = 300.0;
    const double a72 = 72.0 * kDeg2Rad;
    ai.v_air_body = vec3(6000.0 * std::cos(a72), 0.0, 6000.0 * std::sin(a72));
    const AeroOutput hyp = am.evaluate(ai);
    const double ld_hyp = hyp.cl / hyp.cd;
    check(std::fabs(hyp.cd - 1.48) < 0.08 && std::fabs(ld_hyp - 0.28) < 0.05,
          "Hypersonic belly-flop C_D ~ 1.48, L/D ~ 0.28", ld_hyp, 0.28);

    ai.rho = 1.225;
    ai.a_sound = 340.0;
    ai.v_air_body = vec3(60.0 * std::cos(a72), 0.0, 60.0 * std::sin(a72));
    const AeroOutput sub = am.evaluate(ai);
    check(std::fabs(sub.cd - 1.25) < 0.10 && std::fabs(sub.cl - 0.12) < 0.05,
          "Subsonic belly-flop C_D ~ 1.25, C_L ~ 0.12", sub.cd, 1.25);

    // Sutton-Graves check: rho = 4e-4 kg/m^3, V = 6500 m/s, Rn = 1.2 m.
    const HeatingState hs = heating(4e-4, 6500.0, vp.nose_radius);
    const double q_exp = 1.7415e-4 * std::sqrt(4e-4 / 1.2) * std::pow(6500.0, 3.08);
    const double tw_exp = std::pow(q_exp / (0.85 * 5.670374e-8), 0.25);
    check(std::fabs(hs.q_conv - q_exp) / q_exp < 1e-12 && std::fabs(hs.t_wall - tw_exp) < 1e-6,
          "Sutton-Graves q_dot and radiative T_wall exact", std::fabs(hs.t_wall - tw_exp), 1e-6);

    // Blackout trigger checks: on at (70 km, M20), off at (100 km, M24) and (35 km, M6).
    const HeatingState b_high = heating(us76(100000.0).rho, 7550.0, vp.nose_radius);
    const HeatingState b_mid = heating(us76(60000.0).rho, 6000.0, vp.nose_radius);
    const HeatingState b_low = heating(us76(32000.0).rho, 1800.0, vp.nose_radius);
    check(!b_high.blackout && b_mid.blackout && !b_low.blackout,
          "Plasma blackout triggers in mid-entry corridor only", b_mid.plasma, kPlasmaCritical);
}

// 4. 50-seed 15-state ES-EKF NEES consistency + 90 s plasma blackout + tower LiDAR snap-in.
void test_ekf_nees_and_blackout() {
    std::printf("\n--- 50-Seed 15-State ES-EKF Consistency & Blackout ---\n");
    const earth::Site sb = earth::starbase_site();
    const SensorConfig sc;
    const EkfConfig ec;

    // 50-seed Monte Carlo NEES over a 40 s maneuvering trajectory with 5 Hz GPS & 20 Hz baro.
    double nees_total = 0.0;
    int nees_samples = 0;
    const Vec3 we = sb.omega_ned(), pole = sb.spin_axis_ned(), c = sb.center_ned();

    for (int seed = 1; seed <= 50; ++seed) {
        Rng r(static_cast<std::uint64_t>(seed) * 9973ull + 17ull);
        SensorSuite sens(sc, r.fork(1).next());

        // True trajectory: curved decelerating glide in rotating Earth.
        Vec3 p = vec3(1500.0, -2500.0, -18000.0);
        Vec3 v = vec3(-30.0, 120.0, 95.0);
        Quatd q = quat_from_axis_angle(vec3(0.2, 0.8, -0.3), 0.6);

        Mat15 P0 = Mat15::zero();
        const double sp0 = 2.0, sv0 = 0.15, sq0 = 0.05 * kDeg2Rad;
        for (int i = 0; i < 3; ++i) {
            P0(i, i) = sp0 * sp0;
            P0(3 + i, 3 + i) = sv0 * sv0;
            P0(6 + i, 6 + i) = sq0 * sq0;
            P0(9 + i, 9 + i) = sc.bias_a0 * sc.bias_a0;
            P0(12 + i, 12 + i) = sc.bias_g0 * sc.bias_g0;
        }
        NavState x0;
        x0.p = p + vec3(sp0 * r.normal(), sp0 * r.normal(), sp0 * r.normal());
        x0.v = v + vec3(sv0 * r.normal(), sv0 * r.normal(), sv0 * r.normal());
        x0.q = normalize(q * quat_exp(vec3(sq0 * r.normal(), sq0 * r.normal(), sq0 * r.normal())));
        EsEkf ekf;
        ekf.init(x0, P0, ec);

        const double dt = 0.005;
        for (int k = 1; k <= 8000; ++k) {  // 40 s at 200 Hz
            const double t = k * dt;
            // Smooth time-varying specific force & angular rate so biases are observable.
            const Vec3 f_b = vec3(4.0 * std::sin(0.35 * t), 2.5 * std::cos(0.25 * t), -14.0 - 3.0 * std::sin(0.2 * t));
            const Vec3 w_b = vec3(0.08 * std::sin(0.3 * t), 0.10 * std::cos(0.4 * t), -0.06 * std::sin(0.2 * t));
            const Mat3 R0 = dcm(q);
            const Vec3 w_nb = w_b - transpose(R0) * we;
            const Quatd qm = normalize(q * quat_exp(w_nb * (0.5 * dt)));
            q = normalize(q * quat_exp(w_nb * dt));
            const Vec3 rc = p - c;
            const Vec3 a = dcm(qm) * f_b + earth::gravity_j2(rc, pole) - cross(we, v) * 2.0 - cross(we, cross(we, rc));
            v += a * dt;
            p += v * dt - a * (0.5 * dt * dt);

            sens.accumulate(dt, f_b, w_b);
            SensorTruth tr{p, v, q, sb.altitude(p), 0.5, false};
            const SensorFrame fr = sens.sample(t, tr, false);
            ekf.propagate(fr.imu);
            if (fr.gps_new) ekf.update_gps(fr.gps_p, fr.gps_v, sc.gps_sigma_xy, sc.gps_sigma_z, sc.gps_sigma_v);
            if (fr.baro_new) ekf.update_baro(fr.baro_h, sc.baro_sigma);
            if (k >= 2000 && k % 200 == 0) {
                NavState nt{p, v, q, sens.accel_bias(), sens.gyro_bias()};
                nees_total += ekf.nees(nt);
                ++nees_samples;
            }
        }
    }
    const double mean_nees = nees_total / std::max(nees_samples, 1);
    check(mean_nees >= 11.5 && mean_nees <= 18.5, "50-seed 15-state ES-EKF NEES in [11.5, 18.5]", mean_nees, 15.0);

    // 90 s plasma GPS blackout survival + tower LiDAR snap-in (< 0.06 m within 0.5 s).
    Rng r(777);
    SensorSuite sens(sc, 888);
    Vec3 p = vec3(50.0, 50.0, -50000.0);
    Vec3 v = vec3(0.0, 0.0, 120.0);
    Quatd q = Quatd::identity();
    Mat15 P0 = Mat15::zero();
    for (int i = 0; i < 3; ++i) {
        P0(i, i) = 4.0;
        P0(3 + i, 3 + i) = 0.04;
        P0(6 + i, 6 + i) = 1e-6;
        P0(9 + i, 9 + i) = sc.bias_a0 * sc.bias_a0;
        P0(12 + i, 12 + i) = sc.bias_g0 * sc.bias_g0;
    }
    EsEkf ekf;
    ekf.init({p, v, q, Vec3::zero(), Vec3::zero()}, P0, ec);
    const double dt = 0.005;
    double err_bo_exit = 0.0, err_lidar_05s = 0.0;
    // 20 s pre-blackout GPS calibration -> 90 s blackout -> immediate tower LiDAR acquisition.
    for (int k = 1; k <= 24000; ++k) {
        const double t = k * dt;
        const bool in_bo = (t > 20.0 && t <= 110.0);
        if (k == 22001) {
            // Jump truth & filter smoothly into close-in tower LiDAR lock volume (~155 m slant range).
            const Vec3 shift = vec3(15.0, 0.0, -300.0) - p;
            p += shift;
            NavState cur = ekf.state();
            cur.p += shift;
            ekf.init(cur, ekf.cov(), ec);
        }
        const Vec3 f_b = vec3(0.5 * std::sin(0.2 * t), 0.3 * std::cos(0.3 * t), -9.81);
        const Vec3 w_b = vec3(0.02 * std::sin(0.25 * t), 0.03 * std::cos(0.2 * t), 0.0);
        const Mat3 R0 = dcm(q);
        const Vec3 w_nb = w_b - transpose(R0) * we;
        const Quatd qm = normalize(q * quat_exp(w_nb * (0.5 * dt)));
        q = normalize(q * quat_exp(w_nb * dt));
        const Vec3 rc = p - c;
        const Vec3 a = dcm(qm) * f_b + earth::gravity_j2(rc, pole) - cross(we, v) * 2.0 - cross(we, cross(we, rc));
        v += a * dt;
        p += v * dt - a * (0.5 * dt * dt);

        sens.accumulate(dt, f_b, w_b);
        SensorTruth tr{p, v, q, sb.altitude(p), in_bo ? 15.0 : 0.4, in_bo};
        const SensorFrame fr = sens.sample(t, tr, in_bo);
        ekf.propagate(fr.imu);
        if (fr.gps_new) ekf.update_gps(fr.gps_p, fr.gps_v, sc.gps_sigma_xy, sc.gps_sigma_z, sc.gps_sigma_v);
        if (fr.baro_new) ekf.update_baro(fr.baro_h, sc.baro_sigma);
        if (fr.lidar_new) {
            const double sp = sc.lidar_sigma0 + sc.lidar_sigma_k * fr.lidar_range;
            ekf.update_lidar(fr.lidar_p, fr.lidar_q, sp, sc.lidar_sigma_att_deg * kDeg2Rad);
        }
        if (k == 22000) err_bo_exit = norm(ekf.state().p - p);
        if (k == 22100) err_lidar_05s = norm(ekf.state().p - p);  // 0.5 s after LiDAR acquisition
    }
    check(err_bo_exit < 300.0, "90 s plasma blackout EKF drift < 300 m", err_bo_exit, 300.0);
    check(err_lidar_05s < 0.06, "ES-EKF snaps to < 0.06 m within 0.5 s of LiDAR", err_lidar_05s, 0.06);
}

// 5. Full orbital-to-catch closed-loop validation across Presets 1-5.
void test_presets(bool p1_only = false) {
    std::printf("\n--- Full Mach 24 -> Belly-Flop -> SCvx Flip -> Catch Presets 1-5 ---\n");

    // Preset 1: Nominal Orbital Return & Tower Catch.
    {
        SimConfig cfg = make_preset_config(PresetId::NominalCatch, 42);
        Simulation sim(cfg);
        const SimSummary s = sim.run_to_completion();
        std::printf("  Preset 1 summary: t=%.1fs caught=%d pin_r=%.4fm vz=%.3fm/s tilt=%.3fdeg clr=%.2fm "
                    "qdot=%.3fMW/m2 qdyn=%.2fkPa bo=%.1fs(%.1f->%.1fkm) ekf_bo=%.1fm ekf_ldr=%.4fm h2km=%.1fm rev=%d eng=[",
                    s.flight_time, s.caught ? 1 : 0, s.pin_radial_err, s.catch_vz, s.catch_tilt_deg,
                    s.min_tower_clearance, s.peak_qdot * 1e-6, s.peak_qdyn * 1e-3, s.blackout_duration,
                    s.blackout_entry_h * 1e-3, s.blackout_exit_h * 1e-3, s.ekf_err_blackout_exit,
                    s.ekf_err_lidar_05s, s.horiz_range_at_2km, s.bank_reversals);
        for (std::size_t i = 0; i < s.engine_sequence.size(); ++i)
            std::printf("%s%d", i ? "->" : "", s.engine_sequence[i]);
        std::printf("]\n");
        const std::vector<int> exp_seq = {3, 2, 1, 0};
        check(s.caught && s.pin_radial_err < 0.25, "Preset 1: Caught & pin radial error < 0.25 m", s.pin_radial_err, 0.25);
        check(s.catch_vz >= 0.1 && s.catch_vz <= 1.0, "Preset 1: Catch sink rate in [0.1, 1.0] m/s", s.catch_vz, 1.0);
        check(s.catch_tilt_deg < 1.5, "Preset 1: Catch tilt < 1.5 deg", s.catch_tilt_deg, 1.5);
        check(!s.tower_collision && s.min_tower_clearance > 0.0, "Preset 1: Zero tower collision", s.min_tower_clearance, 0.0);
        check(s.engine_sequence == exp_seq, "Preset 1: Engine sequence 3->2->1->0", static_cast<double>(s.engine_sequence.size()), 4.0);
        check(s.peak_qdot < 1.15e6 && s.peak_qdyn < 16.0e3, "Preset 1: Entry corridor heat & q_dyn limits", s.peak_qdot * 1e-6, 1.15);
        check(s.horiz_range_at_2km < 350.0, "Preset 1: 2 km terminal gate range < 350 m", s.horiz_range_at_2km, 350.0);
        check(s.ekf_err_lidar_05s < 0.06, "Preset 1: EKF LiDAR snap-in < 0.06 m", s.ekf_err_lidar_05s, 0.06);
        sim.write_telemetry_csv("data/flight_telemetry.csv");
        if (p1_only) return;
    }

    // Preset 2: 140 km Crossrange Divert.
    {
        SimConfig cfg = make_preset_config(PresetId::CrossrangeDivert, 43);
        cfg.record_telemetry = false;
        Simulation sim(cfg);
        const SimSummary s = sim.run_to_completion();
        std::printf("  Preset 2 summary: t=%.1fs caught=%d pin_r=%.4fm vz=%.3fm/s tilt=%.3fdeg clr=%.2fm rev=%d\n",
                    s.flight_time, s.caught ? 1 : 0, s.pin_radial_err, s.catch_vz, s.catch_tilt_deg,
                    s.min_tower_clearance, s.bank_reversals);
        check(s.caught && s.pin_radial_err < 0.30 && s.bank_reversals >= 1 && !s.tower_collision,
              "Preset 2 (140 km crossrange): Pin error < 0.30 m & S-turns", s.pin_radial_err, 0.30);
    }

    // Preset 3: 18 m/s Terminal Tower Wind Shear.
    {
        SimConfig cfg = make_preset_config(PresetId::TowerWindShear, 44);
        cfg.record_telemetry = false;
        Simulation sim(cfg);
        const SimSummary s = sim.run_to_completion();
        std::printf("  Preset 3 summary: t=%.1fs caught=%d pin_r=%.4fm vz=%.3fm/s tilt=%.3fdeg clr=%.2fm\n",
                    s.flight_time, s.caught ? 1 : 0, s.pin_radial_err, s.catch_vz, s.catch_tilt_deg,
                    s.min_tower_clearance);
        check(s.caught && s.pin_radial_err < 0.35 && !s.tower_collision,
              "Preset 3 (18 m/s wind shear): Pin error < 0.35 m & no hit", s.pin_radial_err, 0.35);
    }

    // Preset 4: 100 s Extended Plasma Blackout.
    {
        SimConfig cfg = make_preset_config(PresetId::ExtendedBlackout, 45);
        cfg.record_telemetry = false;
        Simulation sim(cfg);
        const SimSummary s = sim.run_to_completion();
        std::printf("  Preset 4 summary: t=%.1fs caught=%d pin_r=%.4fm bo=%.1fs ekf_bo=%.1fm raw_bo=%.1fm clr=%.2fm\n",
                    s.flight_time, s.caught ? 1 : 0, s.pin_radial_err, s.blackout_duration,
                    s.ekf_err_blackout_exit, s.raw_imu_err_blackout_exit, s.min_tower_clearance);
        check(s.caught && s.pin_radial_err < 0.30 && s.blackout_duration >= 99.0 && s.ekf_err_blackout_exit < 300.0,
              "Preset 4 (100 s blackout): Pin error < 0.30 m & drift < 300 m", s.pin_radial_err, 0.30);
    }

    // Preset 5: Catch-Gate Abort -> Offshore Divert.
    {
        SimConfig cfg = make_preset_config(PresetId::CatchGateAbort, 46);
        cfg.record_telemetry = false;
        Simulation sim(cfg);
        const SimSummary s = sim.run_to_completion();
        std::printf("  Preset 5 summary: t=%.1fs aborted=%d splashed=%d east=%.1fm vz=%.3fm/s tilt=%.2fdeg clr=%.2fm\n",
                    s.flight_time, s.aborted ? 1 : 0, s.splashed_down ? 1 : 0, s.splash_east_m,
                    s.splash_vz, s.splash_tilt_deg, s.min_tower_clearance);
        check(s.aborted && s.splashed_down && s.min_tower_clearance > 80.0 && s.splash_east_m > 300.0 &&
                  s.splash_vz > 0.0 && s.splash_vz < 3.0 && s.splash_tilt_deg < 5.0,
              "Preset 5 (Abort): Offshore splashdown & > 80 m tower clr", s.min_tower_clearance, 80.0);
    }
}

}  // namespace

int main() {
    test_math_autodiff_qp();
    test_geodesy_and_orbit();
    test_aero_thermal();
    test_ekf_nees_and_blackout();
    test_presets(false);

    std::printf("\n============================================================\n");
    std::printf("Validation summary: %d passed, %d failed\n", g_pass, g_fail);
    std::printf("============================================================\n");
    return g_fail == 0 ? 0 : 1;
}
