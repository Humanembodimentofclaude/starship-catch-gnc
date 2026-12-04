#include "gnc/flight_computer.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

#include "physics/aero_thermal.hpp"

#ifdef STARSHIP_DYNAMICS_HPP
#error "flight_computer.cpp must remain compile-time isolated from dynamics.hpp"
#endif

namespace gnc {

const char* phase_name(FlightPhase p) {
    switch (p) {
        case FlightPhase::HypersonicEntry: return "HYPERSONIC ENTRY";
        case FlightPhase::BellyFlop: return "BELLY-FLOP DESCENT";
        case FlightPhase::PoweredFlip: return "SCVX POWERED FLIP (3 ENG)";
        case FlightPhase::PoweredApproach: return "TOWER APPROACH (2 ENG)";
        case FlightPhase::HoverSettle: return "CHOPSTICK SETTLE (1 ENG)";
        case FlightPhase::OffshoreDivert: return "OFFSHORE DIVERT ABORT";
        case FlightPhase::Caught: return "MECHAZILLA CAUGHT";
        case FlightPhase::SplashedDown: return "OCEAN SPLASHDOWN";
    }
    return "UNKNOWN";
}

FlightComputer::FlightComputer(const VehicleParams& vp, const earth::Site& site, const FlightConfig& cfg)
    : vp_(vp),
      site_(site),
      cfg_(cfg),
      entry_(vp, site, cfg.catch_pin_ned, cfg.entry_cfg),
      belly_(vp, cfg.flip_aim_ned, cfg.flip_heading_rad),
      scvx_(vp, cfg.scvx_cfg),
      ctrl_(vp, cfg.mode == GuidanceMode::ClosedLoopScvx ? ControllerMode::DareLqr : ControllerMode::FixedPid,
            cfg.dt) {
    if (cfg_.mode == GuidanceMode::OpenLoopPid && cfg_.open_loop_bank) {
        entry_.set_open_loop_profile(cfg_.open_loop_bank);
    }
}

void FlightComputer::init(const NavState& x0, const Mat15& P0, double m0_est) {
    ekf_.init(x0, P0, cfg_.ekf_cfg);
    raw_imu_ = x0;
    raw_imu_.ba = Vec3::zero();
    raw_imu_.bg = Vec3::zero();
    mass_est_ = m0_est;
    ctrl_.reset();

    const double h0 = site_.altitude(x0.p);
    phase_ = (h0 < 13500.0) ? FlightPhase::BellyFlop : FlightPhase::HypersonicEntry;
    last_gps_t_ = 0.0;
    last_lidar_t_ = -1e9;
    bank_slewed_ = 0.0;
    pin_off_filt_ = vec3(0.0, 0.0, -(vp_.pin_mid()[0] - vp_.x_cg_dry));
    next_belly_t_ = -1.0;
    plan_ = ScvxSolution{};
    plan_t0_ = 0.0;
    next_replan_t_ = 0.0;
    powered_t0_ = 0.0;
    eng2_t0_ = 0.0;
    eng_mask_ = {false, false, false};
    eng_count_ = 0;
    gate_checked_ = false;
    abort_active_ = false;
    flare_active_ = false;
    flare_t0_ = 0.0;
    hold_t0_ = -1.0;
    z_flare_ref_ = 0.0;
    telem_ = FlightTelemetry{};
    telem_.phase = phase_;
    telem_.nav = x0;
    telem_.raw_imu = raw_imu_;
    telem_.mass_est = mass_est_;
}

void FlightComputer::propagate_raw_imu(const ImuSample& imu) {
    if (imu.dt <= 0.0) return;
    const double dt = imu.dt;
    const Vec3 we = site_.omega_ned();
    const Vec3 pole = site_.spin_axis_ned();
    const Vec3 c = site_.center_ned();
    const Mat3 R0 = dcm(raw_imu_.q);
    const Vec3 w_nb = imu.w - transpose(R0) * we;
    const Quatd qm = normalize(raw_imu_.q * quat_exp(w_nb * (0.5 * dt)));
    raw_imu_.q = normalize(raw_imu_.q * quat_exp(w_nb * dt));
    const Vec3 fn = dcm(qm) * imu.f;
    const Vec3 rc = raw_imu_.p - c;
    const Vec3 a = fn + earth::gravity_j2(rc, pole) - cross(we, raw_imu_.v) * 2.0 - cross(we, cross(we, rc));
    raw_imu_.v += a * dt;
    raw_imu_.p += raw_imu_.v * dt - a * (0.5 * dt * dt);
}

double FlightComputer::compute_h_flip(double vz_down, double horiz_dist) const {
    // Energy-based flip trigger centred around 720 m for nominal 60 m/s belly-flop descent.
    const double vz = std::clamp(vz_down, 30.0, 95.0);
    const double h_energy = -cfg_.catch_pin_ned[2] + 465.0 + (vz * vz) / 30.0 + 0.5 * std::min(horiz_dist, 120.0);
    return std::clamp(h_energy, 650.0, 850.0);
}

Vec3 FlightComputer::cg_target_for_pins(const Quatd& q_des, double x_cg) const {
    const double arm = vp_.pin_mid()[0] - x_cg;
    const Vec3 pin_off = rotate(q_des, vec3(arm, 0.0, 0.0));
    return cfg_.catch_pin_ned - pin_off;
}

void FlightComputer::trigger_divert(double t) {
    if (abort_active_) return;
    abort_active_ = true;
    phase_ = FlightPhase::OffshoreDivert;
    const NavState& x = ekf_.state();
    const MassProps mp = mass_properties(vp_, mass_est_);
    // Divert 450 m East into the offshore splashdown corridor while keeping strictly North of tower;
    // if already > 450 m clear of the tower, descend vertically at the local offshore position.
    if (std::hypot(x.p[0], x.p[1]) < 450.0) {
        const double x_safe = std::max(x.p[0] + 25.0, 65.0);
        divert_target_ = vec3(x_safe, cfg_.divert_east_m, -(mp.x_cg + 0.5));
    } else {
        divert_target_ = vec3(x.p[0], x.p[1], -(mp.x_cg + 0.5));
    }
    if (eng_count_ > 1) {
        eng_mask_ = {true, false, false};
        eng_count_ = 1;
    } else if (eng_count_ == 0) {
        eng_mask_ = {true, false, false};
        eng_count_ = 1;
    }
    if (cfg_.mode == GuidanceMode::ClosedLoopScvx) {
        plan_ = ScvxSolution{};
        run_scvx_replan(t, true);
    }
}

void FlightComputer::run_scvx_replan(double t, bool initial) {
    const NavState& x = ekf_.state();
    const MassProps mp = mass_properties(vp_, mass_est_);
    const double h = site_.altitude(x.p);
    const AtmoState at = us76(h);

    ScvxSpec sp;
    sp.r0 = x.p;
    sp.v0 = x.v;
    sp.m0 = mass_est_;
    sp.x_cg = mp.x_cg;
    sp.engines_now = std::max(eng_count_, 1);
    sp.rho = at.rho;
    sp.h_switch_1eng = cfg_.h_switch_1eng;
    sp.m_min = vp_.m_dry - 1500.0;
    sp.thrust_dir0 = rotate(x.q, vec3(1.0, 0.0, 0.0));
    sp.thrust_dir_f = vec3(0.0, 0.0, -1.0);
    sp.pin_final_dir = true;

    if (phase_ == FlightPhase::OffshoreDivert) {
        sp.catch_mode = false;
        sp.engines_now = 1;
        sp.rf = divert_target_;
        sp.vf = vec3(0.0, 0.0, 0.5);
        sp.pin_initial_dir = false;
    } else {
        sp.catch_mode = true;
        const Quatd q_vert = Controller::attitude_from_thrust(vec3(0.0, 0.0, -1.0), vec3(0.0, -1.0, 0.0));
        sp.rf = cg_target_for_pins(q_vert, mp.x_cg);
        if (eng_count_ == 1) sp.rf[0] += 0.88;  // pre-bias North for single-engine upright flare
        sp.vf = vec3(0.0, 0.0, cfg_.settle_vz);
        // Leave u[0] free inside the thrust cone so 5 Hz MPC replans immediately command corrective tilt.
        sp.pin_initial_dir = false;
    }

    ScvxSolution warm;
    const ScvxSolution* warm_ptr = nullptr;
    if (!initial && plan_.valid && (t - plan_t0_) < plan_.tf - 1.5) {
        warm = scvx_.resample(plan_, t - plan_t0_, sp);
        warm_ptr = &warm;
    }
    const int max_it = initial ? cfg_.scvx_cfg.max_iterations : 3;
    const int qp_it = initial ? cfg_.scvx_cfg.qp_max_iter : 550;
    ScvxSolution sol = scvx_.solve(sp, warm_ptr, max_it, qp_it);
    if (sol.valid) {
        plan_ = std::move(sol);
        plan_t0_ = t;
        telem_.scvx_replans++;
        telem_.scvx_valid = true;
        telem_.scvx_solve_ms = plan_.solve_ms;
        telem_.scvx_kkt_prim = plan_.kkt_prim;
        telem_.scvx_kkt_dual = plan_.kkt_dual;
    }
}

ActuatorCommand FlightComputer::step_open_loop_powered(double t, const NavState& x, double h, double rho, double a_sound) {
    const MassProps mp = mass_properties(vp_, mass_est_);
    const double dt_p = t - powered_t0_;
    const Vec3 xb = rotate(x.q, vec3(1.0, 0.0, 0.0));
    const double tilt = std::acos(std::clamp(-xb[2], -1.0, 1.0));

    // Simple fixed-timeline open-loop flip + fixed PID vertical descent (no SCvx).
    const double h_pin = h + (vp_.pin_mid()[0] - mp.x_cg) * std::max(-xb[2], 0.0);
    const double h_rel = h_pin - (-cfg_.catch_pin_ned[2]);
    if (eng_count_ == 3 && tilt < 20.0 * kDeg2Rad && x.v[2] < 18.0 && dt_p > 2.2) {
        eng_mask_ = {true, true, false};
        eng_count_ = 2;
        eng2_t0_ = t;
        phase_ = FlightPhase::PoweredApproach;
    }
    if (eng_count_ == 2 && (h_rel < cfg_.h_switch_1eng || (x.v[2] < 6.0 && t - eng2_t0_ > 1.8))) {
        eng_mask_ = {true, false, false};
        eng_count_ = 1;
        phase_ = FlightPhase::HoverSettle;
    }

    const Quatd q_vert = Controller::attitude_from_thrust(vec3(0.0, 0.0, -1.0), vec3(0.0, -1.0, 0.0));
    const Vec3 r_tgt = (phase_ == FlightPhase::OffshoreDivert) ? divert_target_ : cg_target_for_pins(q_vert, mp.x_cg);
    const double h_tgt_rel = (phase_ == FlightPhase::OffshoreDivert) ? std::max(h - mp.x_cg, 0.0) : h_rel;
    const double vz_des = (eng_count_ == 3) ? 14.0 : std::clamp(0.20 * std::max(h_tgt_rel, 0.0), cfg_.settle_vz, 16.0);
    const Vec3 v_ref = vec3(0.0, 0.0, vz_des);
    const Vec3 u_ref = vec3(0.0, 0.0, -mass_est_ * earth::kG0);
    const double t_min = eng_count_ * vp_.throttle_min * vp_.thrust_max;
    const double t_max = eng_count_ * vp_.thrust_max;
    const double max_tilt = (eng_count_ == 3) ? 28.0 * kDeg2Rad : 12.0 * kDeg2Rad;
    const Vec3 F_cmd = ctrl_.translation_thrust(x.p, x.v, r_tgt, v_ref, u_ref, mass_est_, cfg_.dt, false, max_tilt,
                                                t_min, t_max);
    const Quatd q_des = Controller::attitude_from_thrust(F_cmd, vec3(0.0, -1.0, 0.0));
    const Vec3 M_cmd = ctrl_.attitude_torque(x.q, ekf_.omega_body(), q_des, Vec3::zero(), mp.inertia,
                                             AttitudeRegime::Powered, cfg_.dt, 0.65);

    const double V = norm(x.v);
    AllocInput ai;
    ai.torque_cmd = M_cmd;
    ai.thrust_cmd = norm(F_cmd);
    ai.engine_on = eng_mask_;
    ai.q_dyn = 0.5 * rho * V * V;
    ai.mach = V / a_sound;
    ai.alpha = (V > 1.0) ? std::acos(std::clamp(dot(xb, x.v) / V, -1.0, 1.0)) : std::numbers::pi;
    ai.x_cg = mp.x_cg;
    ai.fold_flaps = (ai.q_dyn < 400.0);
    const AllocOutput ao = ctrl_.allocate(ai);
    telem_.flap_share = ao.flap_share;
    telem_.rcs_share = ao.rcs_share;
    telem_.tvc_share = ao.tvc_share;
    return ao.cmd;
}

ActuatorCommand FlightComputer::step(const SensorFrame& frame) {
    const double t = frame.t;

    // 1. Navigation: 200 Hz ES-EKF + uncompensated raw-IMU dead reckoning.
    ekf_.propagate(frame.imu);
    propagate_raw_imu(frame.imu);

    if (frame.gps_new) {
        ekf_.update_gps(frame.gps_p, frame.gps_v, cfg_.sensor_cfg.gps_sigma_xy, cfg_.sensor_cfg.gps_sigma_z,
                        cfg_.sensor_cfg.gps_sigma_v);
        last_gps_t_ = t;
    }
    if (frame.baro_new) {
        ekf_.update_baro(frame.baro_h, cfg_.sensor_cfg.baro_sigma);
    }
    if (frame.lidar_new) {
        const double sp = cfg_.sensor_cfg.lidar_sigma0 + cfg_.sensor_cfg.lidar_sigma_k * frame.lidar_range;
        ekf_.update_lidar(frame.lidar_p, frame.lidar_q, sp, cfg_.sensor_cfg.lidar_sigma_att_deg * kDeg2Rad);
        last_lidar_t_ = t;
    }

    const NavState& x = ekf_.state();
    const double h = site_.altitude(x.p);
    const double V = norm(x.v);
    const AtmoState at = us76(h);
    const double q_dyn = 0.5 * at.rho * V * V;
    const double mach = V / at.a;
    const HeatingState hs = heating(at.rho, V, vp_.nose_radius);
    const MassProps mp = mass_properties(vp_, mass_est_);

    const Vec3 xb = rotate(x.q, vec3(1.0, 0.0, 0.0));
    const double tilt = std::acos(std::clamp(-xb[2], -1.0, 1.0));
    const double alpha_est = (V > 1.0) ? std::acos(std::clamp(dot(xb, x.v) / V, -1.0, 1.0)) : std::numbers::pi;
    const Vec3 pin_off = rotate(x.q, vec3(vp_.pin_mid()[0] - mp.x_cg, 0.0, 0.0));
    const Vec3 p_pin = x.p + pin_off;
    const double pin_rad_err = std::hypot(p_pin[0] - cfg_.catch_pin_ned[0], p_pin[1] - cfg_.catch_pin_ned[1]);
    const double pin_alt_err = (-p_pin[2]) - (-cfg_.catch_pin_ned[2]);

    // Detect S-band blackout strictly from sensor loss / air-data telemetry.
    const bool gps_out = (t - last_gps_t_ > 0.65) && (V > 2200.0) && (h > 32000.0) && (h < 95000.0);
    const bool lidar_ok = (t - last_lidar_t_ < 0.25);

    // 2. Terminal contact / MECO checks.
    ActuatorCommand cmd;
    if (phase_ == FlightPhase::Caught || phase_ == FlightPhase::SplashedDown) {
        cmd.flap_deg = {15.0, 15.0, 15.0, 15.0};
        cmd.engine_on = {false, false, false};
        telem_.t = t;
        telem_.phase = phase_;
        telem_.nav = x;
        telem_.raw_imu = raw_imu_;
        telem_.pos_sigma = ekf_.pos_sigma();
        telem_.vel_sigma = ekf_.vel_sigma();
        telem_.att_sigma = ekf_.att_sigma();
        telem_.active_engines = 0;
        return cmd;
    }

    if (frame.pin_contact && !abort_active_ &&
        (phase_ == FlightPhase::HoverSettle || phase_ == FlightPhase::PoweredApproach)) {
        phase_ = FlightPhase::Caught;
        eng_mask_ = {false, false, false};
        eng_count_ = 0;
        cmd.flap_deg = {15.0, 15.0, 15.0, 15.0};
        cmd.engine_on = {false, false, false};
        telem_.t = t;
        telem_.phase = phase_;
        telem_.active_engines = 0;
        return cmd;
    }

    if (phase_ == FlightPhase::OffshoreDivert) {
        const double h_tail = h - mp.x_cg * std::max(-xb[2], 0.0);
        if (h_tail <= 0.8 || h <= mp.x_cg + 0.3) {
            phase_ = FlightPhase::SplashedDown;
            eng_mask_ = {false, false, false};
            eng_count_ = 0;
            cmd.flap_deg = {15.0, 15.0, 15.0, 15.0};
            cmd.engine_on = {false, false, false};
            telem_.t = t;
            telem_.phase = phase_;
            telem_.active_engines = 0;
            return cmd;
        }
    }

    // 3. Phase transitions & abort gate.
    if (phase_ == FlightPhase::HypersonicEntry && h < 14500.0 && mach < 1.8) {
        phase_ = FlightPhase::BellyFlop;
        next_belly_t_ = t;
    }

    if (phase_ == FlightPhase::BellyFlop) {
        const double d_hor = std::hypot(x.p[0] - cfg_.catch_pin_ned[0], x.p[1] - cfg_.catch_pin_ned[1]);
        const double h_flip = compute_h_flip(x.v[2], d_hor);
        if (h <= h_flip) {
            phase_ = FlightPhase::PoweredFlip;
            powered_t0_ = t;
            eng_mask_ = {true, true, true};
            eng_count_ = 3;
            ctrl_.reset();
            if (cfg_.mode == GuidanceMode::ClosedLoopScvx) {
                run_scvx_replan(t, true);
                next_replan_t_ = t + 1.0 / cfg_.scvx_replan_hz;
            }
        }
    }

    // Catch-gate check at h = 350 m (or explicit range-safety abort uplink).
    const bool in_powered_catch =
        (phase_ == FlightPhase::PoweredFlip || phase_ == FlightPhase::PoweredApproach || phase_ == FlightPhase::HoverSettle);
    if (in_powered_catch && !abort_active_) {
        if (frame.abort_cmd && h <= cfg_.h_post_flip_gate + 60.0) {
            gate_checked_ = true;
            trigger_divert(t);
        } else if (!gate_checked_ && h <= cfg_.h_post_flip_gate) {
            gate_checked_ = true;
            if (pin_rad_err > cfg_.gate_max_lat_err || tilt * kRad2Deg > cfg_.gate_max_tilt_deg || frame.abort_cmd) {
                trigger_divert(t);
            }
        }
    }

    // 4. Phase-specific guidance & control.
    if (phase_ == FlightPhase::HypersonicEntry) {
        const EntryCommand ec = entry_.update(t, x.p, x.v, mass_est_, norm(frame.imu.f));
        // Scale bank slew rate with available aerodynamic/RCS authority so reversals never saturate flaps.
        const double bank_rate_dps = std::clamp(4.0 + 12.0 * (q_dyn / 3500.0), 4.0, 16.0);
        const double max_db = bank_rate_dps * kDeg2Rad * cfg_.dt;
        bank_slewed_ += std::clamp(ec.bank - bank_slewed_, -max_db, max_db);
        const Vec3 up = site_.up_ned(x.p);
        const Quatd q_des = Controller::attitude_from_aero(x.v, up, ec.alpha, bank_slewed_);
        const AttitudeRegime reg = (q_dyn < vp_.rcs_q_threshold) ? AttitudeRegime::Exo : AttitudeRegime::Entry;
        // Available per-axis torque capacity (flaps + RCS) for non-overshooting braking curve.
        const double qSL = q_dyn * vp_.s_ref * vp_.l_ref;
        const double fe = 0.70 * std::max(std::sin(alpha_est), 0.15) * (45.0 * kDeg2Rad);
        const double rcs_m = (q_dyn < vp_.rcs_q_threshold) ? vp_.rcs_torque_max : 0.0;
        const Vec3 amax = vec3((rcs_m + 0.55 * qSL * fe * 0.035) / mp.inertia[0],
                               (rcs_m + 0.85 * qSL * fe * 0.12) / mp.inertia[1],
                               (rcs_m + 0.55 * qSL * fe * 0.05) / mp.inertia[2]);
        const Vec3 M_cmd = ctrl_.attitude_torque(x.q, ekf_.omega_body(), q_des, Vec3::zero(), mp.inertia, reg, cfg_.dt,
                                                 0.30, amax);

        AllocInput ai;
        ai.torque_cmd = M_cmd;
        ai.thrust_cmd = 0.0;
        ai.engine_on = {false, false, false};
        ai.q_dyn = q_dyn;
        ai.mach = mach;
        ai.alpha = alpha_est;
        ai.x_cg = mp.x_cg;
        const AllocOutput ao = ctrl_.allocate(ai);
        cmd = ao.cmd;

        telem_.bank_cmd_deg = bank_slewed_ * kRad2Deg;
        telem_.alpha_cmd_deg = ec.alpha * kRad2Deg;
        telem_.range_to_go = ec.range_to_go;
        telem_.heading_err_deg = ec.heading_error * kRad2Deg;
        telem_.bank_reversals = ec.reversals;
        telem_.flap_share = ao.flap_share;
        telem_.rcs_share = ao.rcs_share;
        telem_.tvc_share = ao.tvc_share;
    } else if (phase_ == FlightPhase::BellyFlop) {
        if (cfg_.mode == GuidanceMode::ClosedLoopScvx) {
            if (t >= next_belly_t_) {
                belly_cmd_ = belly_.update(x.p, x.v, h, at.rho, mass_est_);
                next_belly_t_ = t + 0.1;
            }
        } else {
            belly_cmd_.alpha = 72.0 * kDeg2Rad;
            belly_cmd_.heading = cfg_.flip_heading_rad;
            belly_cmd_.lift_dir_h = vec3(std::cos(cfg_.flip_heading_rad), std::sin(cfg_.flip_heading_rad), 0.0);
        }
        // Pre-flip aerodynamic pitch-up (last 90 m before ignition) raises nose above horizontal
        // with zero thrust so the 3-engine flip stays compact and tower-safe.
        const double d_hor_bf = std::hypot(x.p[0] - cfg_.catch_pin_ned[0], x.p[1] - cfg_.catch_pin_ned[1]);
        const double h_fl = compute_h_flip(x.v[2], d_hor_bf);
        Quatd q_des = Controller::attitude_from_bellyflop(x.v, belly_cmd_.lift_dir_h, belly_cmd_.alpha);
        if (cfg_.mode == GuidanceMode::ClosedLoopScvx && h < h_fl + 160.0) {
            const Vec3 pre_dir = vec3(std::cos(cfg_.flip_heading_rad) * 0.78, std::sin(cfg_.flip_heading_rad) * 0.78, -0.62);
            q_des = Controller::attitude_from_thrust(pre_dir, vec3(0.0, -1.0, 0.0));
        }
        const Vec3 M_cmd = ctrl_.attitude_torque(x.q, ekf_.omega_body(), q_des, Vec3::zero(), mp.inertia,
                                                 AttitudeRegime::BellyFlop, cfg_.dt, 0.55);
        AllocInput ai;
        ai.torque_cmd = M_cmd;
        ai.thrust_cmd = 0.0;
        ai.engine_on = {false, false, false};
        ai.q_dyn = q_dyn;
        ai.mach = mach;
        ai.alpha = alpha_est;
        ai.x_cg = mp.x_cg;
        const AllocOutput ao = ctrl_.allocate(ai);
        cmd = ao.cmd;

        telem_.bank_cmd_deg = 0.0;
        telem_.alpha_cmd_deg = belly_cmd_.alpha * kRad2Deg;
        telem_.range_to_go = std::hypot(x.p[0] - cfg_.catch_pin_ned[0], x.p[1] - cfg_.catch_pin_ned[1]);
        telem_.flap_share = ao.flap_share;
        telem_.rcs_share = ao.rcs_share;
        telem_.tvc_share = ao.tvc_share;
    } else if (cfg_.mode == GuidanceMode::OpenLoopPid) {
        cmd = step_open_loop_powered(t, x, h, at.rho, at.a);
    } else {
        // Powered SCvx + DARE LQR (PoweredFlip -> PoweredApproach -> HoverSettle or OffshoreDivert).
        const double dt_p = t - powered_t0_;
        if (phase_ == FlightPhase::PoweredFlip) {
            // Shut down outer engine 3 once pitch-up completes and sink rate is arrested below 26 m/s,
            // leaving 2 engines with ample braking authority to zero horizontal flip velocity.
            if (((tilt < 24.0 * kDeg2Rad && x.v[2] < 26.0) || x.v[2] < 16.0) && dt_p > 1.5) {
                eng_mask_ = {true, true, false};
                eng_count_ = 2;
                eng2_t0_ = t;
                phase_ = FlightPhase::PoweredApproach;
                run_scvx_replan(t, true);
                next_replan_t_ = t + 1.0 / cfg_.scvx_replan_hz;
            }
        } else if (phase_ == FlightPhase::PoweredApproach) {
            const double vh = std::hypot(x.v[0], x.v[1]);
            const double dt2 = t - eng2_t0_;
            // Hold 2 engines while arresting vertical & horizontal flip drift, then drop to 1 engine
            // before 2-engine minimum thrust reverses vertical motion upward.
            if (pin_alt_err < cfg_.h_switch_1eng || (x.v[2] < 2.5 && dt2 > 0.8) ||
                (x.v[2] < 10.0 && vh < 8.0 && dt2 > 1.2) || dt2 > 3.5) {
                eng_mask_ = {true, false, false};
                eng_count_ = 1;
                phase_ = FlightPhase::HoverSettle;
                run_scvx_replan(t, true);
                next_replan_t_ = t + 1.0 / cfg_.scvx_replan_hz;
            }
        }

        // Online 5 Hz SCvx replanning once flip is past initial 45 deg pitch-up and above final settle band.
        const bool in_final_settle = (phase_ == FlightPhase::HoverSettle && pin_alt_err < 35.0);
        const bool in_divert_settle = (phase_ == FlightPhase::OffshoreDivert && h < mp.x_cg + 65.0);
        const bool flipping_up = (phase_ == FlightPhase::PoweredFlip && tilt > 35.0 * kDeg2Rad);
        if (!in_final_settle && !in_divert_settle && !flipping_up && t >= next_replan_t_) {
            const double t_rem = plan_.valid ? (plan_.tf - (t - plan_t0_)) : 0.0;
            if (!plan_.valid || t_rem > 2.5) {
                run_scvx_replan(t, !plan_.valid);
            }
            const double rhz = (phase_ == FlightPhase::HoverSettle || phase_ == FlightPhase::OffshoreDivert)
                                   ? std::min(cfg_.scvx_replan_hz, 2.5)
                                   : cfg_.scvx_replan_hz;
            next_replan_t_ = t + 1.0 / rhz;
        }

        Vec3 r_ref, v_ref, u_ref;
        double m_ref = mass_est_;
        bool use_int = false;
        double max_tilt = 24.0 * kDeg2Rad;
        double max_rate = 0.85;

        if (in_final_settle) {
            // Routh-stable pin regulation: Center-of-Percussion feedback eliminates the tail-gimbal
            // zero, while a slow tau = 6 s filter on the residual (pin_off - cop_now) cancels steady
            // coastal wind lean (-20 dB loop gain at crossover) to place catch pins at (0, 0, -115).
            use_int = true;
            max_tilt = 12.0 * kDeg2Rad;
            max_rate = 0.45;
            const double arm = vp_.pin_mid()[0] - mp.x_cg;
            const double l_cop_s = std::clamp(mp.inertia[1] / (mass_est_ * std::max(mp.x_cg - vp_.engines[0].pos[0], 5.0)), 5.0, 20.0);
            const Vec3 cop_s = rotate(x.q, vec3(l_cop_s, 0.0, 0.0));
            const Vec3 t_cg_s = thrust_axis_through_cg(vp_, mp.x_cg, eng_mask_);
            const double trim_ang_s = std::acos(std::clamp(t_cg_s[0], -1.0, 1.0));
            const Vec3 zb_now = rotate(x.q, vec3(0.0, 0.0, 1.0));
            const double zh_n = std::hypot(zb_now[0], zb_now[1]);
            const Vec3 z_dir = (zh_n > 1e-6) ? vec3(zb_now[0] / zh_n, zb_now[1] / zh_n, 0.0) : vec3(-1.0, 0.0, 0.0);
            const Vec3 trim_pin_diff = z_dir * ((arm - l_cop_s) * std::sin(trim_ang_s));
            const Vec3 res_now = vec3((pin_off[0] - cop_s[0]) - trim_pin_diff[0],
                                      (pin_off[1] - cop_s[1]) - trim_pin_diff[1], 0.0);
            const double h_cg_tgt = (-cfg_.catch_pin_ned[2]) - arm;
            const double h_cg_err = h - h_cg_tgt;
            const double vh = std::hypot(x.v[0], x.v[1]);
            // Engage position integrator once near the terminal hold (h_cg_err < 10 m) so approach
            // braking transients do not wind up pos_int_, while preserving full steady wind rejection.
            use_int = (h_cg_err < 10.0);
            const double alpha_w = cfg_.dt / (3.5 + cfg_.dt);
            if (!flare_active_ && h_cg_err < 10.0 && vh < 2.0) {
                pin_off_filt_[0] += (res_now[0] - pin_off_filt_[0]) * alpha_w;
                pin_off_filt_[1] += (res_now[1] - pin_off_filt_[1]) * alpha_w;
            }
            const double wind_off_x = std::clamp(pin_off_filt_[0], -2.2, 2.2);
            const double wind_off_y = std::clamp(pin_off_filt_[1], -2.2, 2.2);
            // Analytical CG lead (+0.95 m opposite Engine 0's 5 deg lean) cancels the closed-form
            // tail-gimbal CG shift + residual contact pin lever during the upright flare (1.60 -> 0.60 m).
            const Vec3 flare_lead = z_dir * (-0.95);
            const Vec3 cop_trim = z_dir * (l_cop_s * std::sin(trim_ang_s));
            const double cop_x_now = x.p[0] + (cop_s[0] - cop_trim[0]);
            const double cop_y_now = x.p[1] + (cop_s[1] - cop_trim[1]);
            const double tgt_x = cfg_.catch_pin_ned[0] + flare_lead[0] - wind_off_x;
            const double tgt_y = cfg_.catch_pin_ned[1] + flare_lead[1] - wind_off_y;
            const double cop_err = std::hypot(cop_x_now - tgt_x, cop_y_now - tgt_y);
            const Vec3 pi_now = ctrl_.pos_integral();
            const Vec3 eq_off_cop = vec3(l_cop_s * (0.045 * pi_now[0]) / earth::kG0,
                                         l_cop_s * (0.045 * pi_now[1]) / earth::kG0, 0.0);
            const double pitch_dev = std::fabs((cop_s[0] - cop_trim[0]) - eq_off_cop[0]);
            if (!flare_active_ && h_cg_err < 3.6 && std::fabs(x.v[2]) < 0.45 && cop_err < 0.25 &&
                pitch_dev < 0.35 && vh < 0.25 && norm(ekf_.omega_body()) < 0.05) {
                flare_active_ = true;
                flare_t0_ = t;
                z_flare_ref_ = x.p[2];
            }
            double vz_des = std::clamp(0.42 * std::max(h_cg_err, 0.0), 0.45, 9.5);
            double z_cg_ref = std::min(x.p[2] + vz_des * 0.25, -h_cg_tgt + 0.5);
            if (flare_active_) {
                // Smooth 0.6 s velocity ramp into a constant 0.50 m/s settle (no thrust-minimum transient).
                vz_des = 0.50 * std::clamp((t - flare_t0_) / 0.6, 0.0, 1.0);
                z_flare_ref_ = std::min(z_flare_ref_ + vz_des * cfg_.dt, -h_cg_tgt + 0.6);
                z_cg_ref = z_flare_ref_;
            } else if (h_cg_err < 7.5) {
                // Hold 2.6 m above the catch point until CoP lateral alignment & pitch trim settle.
                vz_des = std::clamp(0.45 * (h_cg_err - 2.6), -1.0, 2.8);
                z_cg_ref = -(h_cg_tgt + 2.6);
            }
            r_ref = vec3(tgt_x, tgt_y, z_cg_ref);
            r_ref[0] = std::max(r_ref[0], cfg_.scvx_cfg.x_keepout + 1.0);
            v_ref = vec3(0.0, 0.0, vz_des);
            u_ref = vec3(0.0, 0.0, -mass_est_ * earth::kG0);
        } else if (in_divert_settle) {
            // Vertical ocean splashdown over the fixed offshore divert target (Routh-stable with CoP feedback).
            use_int = true;
            max_tilt = 14.0 * kDeg2Rad;
            max_rate = 0.45;
            const double h_tail = std::max(h - mp.x_cg, 0.0);
            const double vh = std::hypot(x.v[0], x.v[1]);
            double vz_des = std::clamp(0.24 * h_tail, 1.2, 7.5);
            double z_ref = (h_tail < 4.5) ? x.p[2] : (x.p[2] + vz_des * 0.25);
            if (mass_est_ > vp_.m_dry + 2500.0 && h_tail > 4.5 && h_tail < 14.0 &&
                (vh > 2.5 || tilt * kRad2Deg > 7.0)) {
                vz_des = std::clamp(0.45 * (h_tail - 8.0), -1.0, 2.0);
                z_ref = -(mp.x_cg + 8.0);
            }
            r_ref = vec3(divert_target_[0], divert_target_[1], z_ref);
            v_ref = vec3(0.0, 0.0, vz_des);
            u_ref = vec3(0.0, 0.0, -mass_est_ * earth::kG0);
        } else if (plan_.valid) {
            const double tau_t = t - plan_t0_;
            plan_.sample(tau_t, r_ref, v_ref, u_ref, m_ref);
            if (phase_ == FlightPhase::HoverSettle) {
                // Keep wind-lean residual filter zeroed and integrator off during 5 Hz SCvx replanning
                // so re-anchored SCvx references never wind up pos_int_.
                pin_off_filt_ = Vec3::zero();
                use_int = false;
                if (h < 220.0) r_ref[0] = std::max(r_ref[0], -1.5);
                double t_deg = 12.0;
                if (h >= 395.0) t_deg = 14.0;
                else if (h > 335.0) t_deg = std::clamp(6.1 + 0.26 * std::max(h - 365.0, 0.0), 6.1, 14.0);
                max_tilt = t_deg * kDeg2Rad;
                max_rate = 0.50;
            } else if (phase_ == FlightPhase::PoweredApproach) {
                use_int = false;
                max_tilt = 15.0 * kDeg2Rad;
                max_rate = 0.55;
            } else if (phase_ == FlightPhase::OffshoreDivert) {
                use_int = false;
                max_tilt = 24.0 * kDeg2Rad;
                max_rate = 0.55;
            }
        } else {
            const Quatd q_vert = Controller::attitude_from_thrust(vec3(0.0, 0.0, -1.0), vec3(0.0, -1.0, 0.0));
            r_ref = (phase_ == FlightPhase::OffshoreDivert) ? divert_target_ : cg_target_for_pins(q_vert, mp.x_cg);
            v_ref = vec3(0.0, 0.0, 10.0);
            u_ref = vec3(0.0, 0.0, -mass_est_ * earth::kG0);
            max_tilt = 20.0 * kDeg2Rad;
        }

        // Center-of-percussion position & velocity (l_cop = I_yy / (m * L)) analytically cancels
        // the non-minimum-phase tail-wags-dog lateral gimbal force during vertical TVC regulation.
        const double t_min = eng_count_ * vp_.throttle_min * vp_.thrust_max;
        const double t_max = eng_count_ * vp_.thrust_max;
        Vec3 r_ctrl = x.p;
        Vec3 v_ctrl = x.v;
        const double h_cg_e_now = h - ((-cfg_.catch_pin_ned[2]) - (vp_.pin_mid()[0] - mp.x_cg));
        const bool in_upright_flare = (in_final_settle && flare_active_ && h_cg_e_now < 1.60);
        if (phase_ == FlightPhase::HoverSettle || phase_ == FlightPhase::PoweredApproach ||
            phase_ == FlightPhase::OffshoreDivert) {
            const double arm_e = std::max(mp.x_cg - vp_.engines[0].pos[0], 5.0);
            const double l_cop = std::clamp(mp.inertia[1] / (mass_est_ * arm_e), 5.0, 20.0);
            const Vec3 cop_now = rotate(x.q, vec3(l_cop, 0.0, 0.0));
            const Vec3 cop_vel = rotate(x.q, cross(ekf_.omega_body(), vec3(l_cop, 0.0, 0.0)));
            // Subtract the open-loop geometric trim lean along actual body +z_B horizontal axis.
            const Vec3 t_cg_c = thrust_axis_through_cg(vp_, mp.x_cg, eng_mask_);
            const double trim_ang_c = std::acos(std::clamp(t_cg_c[0], -1.0, 1.0));
            const Vec3 zb_c = rotate(x.q, vec3(0.0, 0.0, 1.0));
            const double zh_c = std::hypot(zb_c[0], zb_c[1]);
            const Vec3 zd_c = (zh_c > 1e-6) ? vec3(zb_c[0] / zh_c, zb_c[1] / zh_c, 0.0) : vec3(-1.0, 0.0, 0.0);
            double tb_c = 1.0;
            if (in_divert_settle && (h - mp.x_cg) < 4.5)
                tb_c = std::clamp(((h - mp.x_cg) - 1.5) / 3.0, 0.0, 1.0);
            const Vec3 cop_trim = (eng_count_ == 1) ? zd_c * (l_cop * std::sin(trim_ang_c * tb_c)) : Vec3::zero();
            // Keep CoP feedback on y even during the pitch-axis upright flare so yaw never rings.
            if (!in_upright_flare) {
                r_ctrl[0] = x.p[0] + (cop_now[0] - cop_trim[0]);
                v_ctrl[0] = x.v[0] + cop_vel[0];
            }
            r_ctrl[1] = x.p[1] + (cop_now[1] - cop_trim[1]);
            v_ctrl[1] = x.v[1] + cop_vel[1];
        }
        Vec3 F_cmd = ctrl_.translation_thrust(r_ctrl, v_ctrl, r_ref, v_ref, u_ref, mass_est_, cfg_.dt, use_int,
                                              max_tilt, t_min, t_max);

        double thrust_mag = norm(F_cmd);
        Quatd q_des = Controller::attitude_from_thrust(F_cmd, vec3(0.0, -1.0, 0.0));
        // Align the active engine cluster's zero-torque thrust line (through CG) with F_cmd
        // so single/dual-engine radial offsets produce zero lateral force bias. During the final
        // 1.05 m upright alignment flare, smoothly ramp only the geometric pitch lean to zero on
        // top of the DC wind-equilibrium pitch while keeping closed-loop lateral (y) control active.
        if (eng_count_ == 1 || eng_count_ == 2) {
            const double arm = vp_.pin_mid()[0] - mp.x_cg;
            const double h_cg_err = h - ((-cfg_.catch_pin_ned[2]) - arm);
            double trim_blend = 1.0;
            if (in_final_settle && flare_active_ && h_cg_err < 1.60) {
                trim_blend = std::clamp((h_cg_err - 0.60) / 1.00, 0.0, 1.0);
                // Replace x thrust demand with DC wind-trim feedforward so position feedback does
                // not fight the 1.9 s geometric pitch-up flare, while preserving full y & z control.
                const Vec3 pi_f = ctrl_.pos_integral();
                Vec3 F_fl = F_cmd;
                F_fl[0] = mass_est_ * (0.045 * pi_f[0]);
                q_des = Controller::attitude_from_thrust(F_fl, vec3(0.0, -1.0, 0.0));
            } else if (in_divert_settle && (h - mp.x_cg) < 4.5) {
                trim_blend = std::clamp(((h - mp.x_cg) - 1.5) / 3.0, 0.0, 1.0);
            }
            const Vec3 t_cg = thrust_axis_through_cg(vp_, mp.x_cg, eng_mask_);
            const Vec3 ax = cross(t_cg, vec3(1.0, 0.0, 0.0));
            const double an = norm(ax);
            if (an > 1e-9 && trim_blend > 0.0) {
                const double ang = std::acos(std::clamp(t_cg[0], -1.0, 1.0)) * trim_blend;
                q_des = normalize(q_des * quat_exp(ax * (ang / an)));
            }
            if (in_divert_settle && (h - mp.x_cg) < 4.5) {
                const Quatd q_vert = Controller::attitude_from_thrust(vec3(0.0, 0.0, -1.0), vec3(0.0, -1.0, 0.0));
                const double vb = 1.0 - trim_blend;
                const Vec3 ev = attitude_error(q_des, q_vert);
                q_des = normalize(q_des * quat_exp(vec3(ev[0] * 0.2 * vb, ev[1] * 0.90 * vb, ev[2] * 0.50 * vb)));
            }
        }
        if (phase_ == FlightPhase::PoweredFlip) {
            if (tilt > 24.0 * kDeg2Rad) {
                // Crisp 42% 3-engine pitch-up with rate bounded to 0.65 rad/s so the 25 deg/s gimbal
                // smoothly brakes to vertical without overshoot or excessive Southward translation.
                q_des = Controller::attitude_from_thrust(vec3(0.0, 0.0, -1.0), vec3(0.0, -1.0, 0.0));
                thrust_mag = 0.42 * t_max;
                max_rate = 0.65;
            } else {
                // Once upright (< 24 deg), brake sink rate & horizontal drift smoothly into 2-engine approach.
                const Vec3 f_brake = vec3(-mass_est_ * 0.55 * x.v[0], -mass_est_ * 0.55 * x.v[1],
                                          -std::max(0.65 * t_max, norm(F_cmd)));
                const double fh = std::hypot(f_brake[0], f_brake[1]);
                const double fh_max = (-f_brake[2]) * std::tan(24.0 * kDeg2Rad);
                Vec3 fb = f_brake;
                if (fh > fh_max && fh > 1e-6) { fb[0] *= fh_max / fh; fb[1] *= fh_max / fh; }
                q_des = Controller::attitude_from_thrust(fb, vec3(0.0, -1.0, 0.0));
                thrust_mag = std::clamp(norm(fb), 0.65 * t_max, t_max);
                max_rate = 0.55;
            }
        }

        const Vec3 M_cmd = ctrl_.attitude_torque(x.q, ekf_.omega_body(), q_des, Vec3::zero(), mp.inertia,
                                                 AttitudeRegime::Powered, cfg_.dt, max_rate);

        AllocInput ai;
        ai.torque_cmd = M_cmd;
        ai.thrust_cmd = thrust_mag;
        ai.engine_on = eng_mask_;
        ai.q_dyn = q_dyn;
        ai.mach = mach;
        ai.alpha = alpha_est;
        ai.x_cg = mp.x_cg;
        ai.fold_flaps = (phase_ == FlightPhase::HoverSettle || phase_ == FlightPhase::OffshoreDivert || q_dyn < 350.0);
        const AllocOutput ao = ctrl_.allocate(ai);
        cmd = ao.cmd;

        telem_.range_to_go = (phase_ == FlightPhase::OffshoreDivert)
                                 ? std::hypot(x.p[0] - divert_target_[0], x.p[1] - divert_target_[1])
                                 : pin_rad_err;
        telem_.flap_share = ao.flap_share;
        telem_.rcs_share = ao.rcs_share;
        telem_.tvc_share = ao.tvc_share;
    }

    // 5. Propagate onboard estimated propellant mass from commanded throttle (no truth peek).
    double thr_sum = 0.0;
    for (std::size_t i = 0; i < 3; ++i)
        if (cmd.engine_on[i]) thr_sum += cmd.throttle[i] * vp_.thrust_max;
    mass_est_ = std::max(vp_.m_dry - 2000.0, mass_est_ - (thr_sum / (vp_.isp * earth::kG0)) * frame.imu.dt);

    // 6. Populate flight software telemetry.
    telem_.t = t;
    telem_.phase = phase_;
    telem_.nav = x;
    telem_.raw_imu = raw_imu_;
    telem_.pos_sigma = ekf_.pos_sigma();
    telem_.vel_sigma = ekf_.vel_sigma();
    telem_.att_sigma = ekf_.att_sigma();
    telem_.mass_est = mass_est_;
    telem_.alt_est = h;
    telem_.speed_est = V;
    telem_.mach_est = mach;
    telem_.q_dyn_est = q_dyn;
    telem_.q_conv_est = hs.q_conv;
    telem_.active_engines = eng_count_;
    telem_.engine_cmd = cmd.engine_on;
    telem_.throttle_cmd = cmd.throttle;
    telem_.flap_cmd = cmd.flap_deg;
    telem_.tilt_deg = tilt * kRad2Deg;
    telem_.pin_radial_err = pin_rad_err;
    telem_.pin_alt_err = pin_alt_err;
    telem_.gps_blackout = gps_out;
    telem_.lidar_locked = lidar_ok;
    telem_.abort_active = abort_active_;
    telem_.gate_checked = gate_checked_;
    return cmd;
}

}  // namespace gnc
