#include "sim/simulation.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <numbers>

namespace gnc {

const char* preset_name(PresetId id) {
    switch (id) {
        case PresetId::NominalCatch: return "Preset 1: Nominal Orbital Return & Tower Catch";
        case PresetId::CrossrangeDivert: return "Preset 2: 140 km Crossrange Divert (S-Turns)";
        case PresetId::TowerWindShear: return "Preset 3: 18 m/s Terminal Tower Wind Shear";
        case PresetId::ExtendedBlackout: return "Preset 4: 100 s Extended Plasma Blackout";
        case PresetId::CatchGateAbort: return "Preset 5: Catch-Gate Abort -> Offshore Divert";
    }
    return "Unknown Preset";
}

SimConfig make_preset_config(PresetId id, std::uint64_t seed, GuidanceMode mode) {
    SimConfig c;
    c.preset = id;
    c.mode = mode;
    c.seed = seed;
    switch (id) {
        case PresetId::NominalCatch:
            break;
        case PresetId::CrossrangeDivert:
            c.disp.crossrange_km = 140.0;
            break;
        case PresetId::TowerWindShear:
            c.disp.shear_speed = 18.0;
            c.disp.shear_dir_deg = 95.0;  // strong coastal Eastward crosswind across tower & chopsticks
            break;
        case PresetId::ExtendedBlackout:
            c.disp.forced_blackout_s = 100.0;
            break;
        case PresetId::CatchGateAbort:
            c.disp.induce_gate_offset = true;
            c.disp.shear_speed = 12.0;
            c.disp.shear_dir_deg = 90.0;
            break;
    }
    return c;
}

Simulation::Simulation(const SimConfig& cfg) : cfg_(cfg), site_(earth::starbase_site()) { reset(cfg); }

void Simulation::init_entry_state(RigidState& s0, NavState& x0, Mat15& P0) const {
    if (cfg_.start_at_terminal) {
        // Optional terminal-only start at h = 2,400 m for fast unit checks.
        s0.p = vec3(90.0, -25.0, -2400.0);
        s0.v = vec3(-1.0, 1.5, 62.0);
        s0.q = Controller::attitude_from_bellyflop(s0.v, vec3(-1.0, 0.0, 0.0), 72.0 * kDeg2Rad);
        s0.w = transpose(dcm(s0.q)) * site_.omega_ned();
        s0.m = vp_.m_wet;
    } else {
        // Compute nominal downrange for entry interface (h=120 km, V=7550 m/s, gamma=-1.35 deg)
        // at mid-corridor bank 50 deg, adjusted for rotating-Earth Eastward Eotvos lift.
        EntryGuidance pred(vp_, site_, vec3(0.0, 0.0, -115.0));
        const double h_ei = 120000.0;
        const double v_ei = 7550.0;
        const double gamma_nom = -1.35 * kDeg2Rad;
        const double brg_from_site = 258.0 * kDeg2Rad;
        // Fixed-point match of entry interface (lat, az) to mid-corridor bank 50 deg.
        double range_m = 4800000.0;
        for (int it = 0; it < 3; ++it) {
            const earth::LLA tmp = earth::destination(site_.origin(), brg_from_site, range_m);
            const double az_tmp = earth::initial_bearing(tmp, site_.origin());
            const PredictResult pr = pred.predict(earth::kRadius + h_ei, v_ei, gamma_nom, 50.0 * kDeg2Rad, vp_.m_wet,
                                                  tmp.lat, az_tmp);
            range_m = pr.range;
        }
        earth::LLA ei_lla = earth::destination(site_.origin(), brg_from_site, range_m);
        if (cfg_.disp.crossrange_km != 0.0) {
            // Offset perpendicular to approach track (Northward for positive crossrange_km).
            const double perp_brg = brg_from_site + 0.5 * std::numbers::pi;
            ei_lla = earth::destination(ei_lla, perp_brg, cfg_.disp.crossrange_km * 1000.0);
        }
        ei_lla.alt = h_ei;
        s0.p = site_.lla_to_ned(ei_lla);

        // Velocity along great-circle bearing from nominal track point toward Starbase (+ dispersions).
        const earth::LLA nom_lla = earth::destination(site_.origin(), brg_from_site, range_m);
        const double az = earth::initial_bearing(nom_lla, site_.origin()) + cfg_.disp.d_azimuth_deg * kDeg2Rad;
        const double gamma = gamma_nom + cfg_.disp.d_gamma_deg * kDeg2Rad;

        const Vec3 up = site_.up_ned(s0.p);
        const Vec3 east = normalized(cross(site_.spin_axis_ned(), up));
        const Vec3 north = cross(up, east);
        const Vec3 horiz = north * std::cos(az) + east * std::sin(az);
        s0.v = horiz * (v_ei * std::cos(gamma)) + up * (v_ei * std::sin(gamma));
        s0.q = Controller::attitude_from_aero(s0.v, up, 72.0 * kDeg2Rad, 0.0);
        s0.w = transpose(dcm(s0.q)) * site_.omega_ned();
        s0.m = vp_.m_dry * cfg_.disp.dry_mass_scale + (vp_.m_wet - vp_.m_dry);
    }

    // Statistically consistent initial navigation state error drawn from P0.
    const SensorConfig sc;
    P0 = Mat15::zero();
    const double sp0 = 2.0, sv0 = 0.15, sq0 = 0.05 * kDeg2Rad;
    for (int i = 0; i < 3; ++i) {
        P0(i, i) = sp0 * sp0;
        P0(3 + i, 3 + i) = sv0 * sv0;
        P0(6 + i, 6 + i) = sq0 * sq0;
        P0(9 + i, 9 + i) = sc.bias_a0 * sc.bias_a0;
        P0(12 + i, 12 + i) = sc.bias_g0 * sc.bias_g0;
    }
    Rng nav_rng = Rng(cfg_.seed).fork(101);
    x0.p = s0.p + vec3(sp0 * nav_rng.normal(), sp0 * nav_rng.normal(), sp0 * nav_rng.normal());
    x0.v = s0.v + vec3(sv0 * nav_rng.normal(), sv0 * nav_rng.normal(), sv0 * nav_rng.normal());
    x0.q = normalize(s0.q * quat_exp(vec3(sq0 * nav_rng.normal(), sq0 * nav_rng.normal(), sq0 * nav_rng.normal())));
    x0.ba = Vec3::zero();
    x0.bg = Vec3::zero();
}

void Simulation::reset(const SimConfig& cfg) {
    cfg_ = cfg;
    vp_ = VehicleParams{};
    vp_.m_dry *= cfg_.disp.dry_mass_scale;
    atm_.density_scale = cfg_.disp.rho_scale;

    WindConfig wcfg;
    wcfg.shear_speed = cfg_.disp.shear_speed;
    wcfg.shear_dir_deg = cfg_.disp.shear_dir_deg;
    wind_ = std::make_unique<WindField>(wcfg, Rng(cfg_.seed).fork(202).next());
    dyn_ = std::make_unique<Dynamics>(vp_, site_, atm_, wind_.get());
    act_ = std::make_unique<Actuators>(vp_);
    sens_ = std::make_unique<SensorSuite>(SensorConfig{}, Rng(cfg_.seed).fork(303).next());

    FlightConfig fcfg;
    fcfg.mode = cfg_.mode;
    fcfg.m0_est = vp_.m_wet;
    fcfg.open_loop_bank = cfg_.open_loop_bank;
    fsw_ = std::make_unique<FlightComputer>(vp_, site_, fcfg);

    RigidState s0;
    NavState x0;
    Mat15 P0;
    init_entry_state(s0, x0, P0);
    state_ = s0;
    fsw_->init(x0, P0, vp_.m_wet);

    last_cmd_ = ActuatorCommand{};
    dist_ = Disturbances{};
    dist_.flap_effectiveness = cfg_.disp.flap_eff_scale;
    dist_.cd_scale = cfg_.disp.cd_scale;
    chops_ = ChopstickState{};

    t_ = 0.0;
    done_ = false;
    manual_blackout_ = false;
    manual_abort_ = false;
    forced_bo_start_ = -1.0;
    in_blackout_ = false;
    bo_t_start_ = -1.0;
    lidar_first_t_ = -1.0;
    recorded_lidar_05s_ = false;
    recorded_2km_ = false;
    next_log_t_ = 0.0;
    next_trail_t_ = 0.0;
    nees_sum_ = 0.0;
    nees_cnt_ = 0;
    post_done_t_ = 0.0;
    last_eng_seq_ = 0;

    summary_ = SimSummary{};
    summary_.preset = cfg_.preset;
    summary_.mode = cfg_.mode;
    summary_.seed = cfg_.seed;
    log_.clear();
    trail_.clear();
    if (cfg_.record_telemetry) log_.reserve(4096);
    trail_.reserve(2048);

    // Seed initial dynamics output cleanly at t = 0.
    RigidState s_tmp = state_;
    dyn_->step(0.0, 0.0, s_tmp, *act_, dist_);
    record_sample();
}

void Simulation::inject_coastal_gust() {
    wind_->inject_gust(t_, 18.0, 95.0, 8.0);
}

Vec3 Simulation::true_pin_mid() const {
    const MassProps mp = mass_properties(vp_, state_.m);
    const double arm = vp_.pin_mid()[0] - mp.x_cg;
    return state_.p + rotate(state_.q, vec3(arm, 0.0, 0.0));
}

double Simulation::compute_tower_clearance(const RigidState& s) const {
    // Tower steel truss AABB in NED: x in [-23.5, -12.5], y in [-5.5, 5.5], z in [-146.0, 0.0].
    const MassProps mp = mass_properties(vp_, s.m);
    const Vec3 xb = rotate(s.q, vec3(1.0, 0.0, 0.0));
    const double rad = 0.5 * vp_.diameter;
    double best = 1e9;
    for (int i = 0; i <= 10; ++i) {
        const double x_b = (vp_.length * i) / 10.0;
        const Vec3 pt = s.p + xb * (x_b - mp.x_cg);
        const double dx = std::max({-23.5 - pt[0], 0.0, pt[0] - (-12.5)});
        const double dy = std::max({-5.5 - pt[1], 0.0, pt[1] - 5.5});
        const double dz = std::max({-146.0 - pt[2], 0.0, pt[2] - 0.0});
        const double dist = std::sqrt(dx * dx + dy * dy + dz * dz) - rad;
        if (dist < best) best = dist;
    }
    return best;
}

void Simulation::update_chopsticks_and_metrics(double dt) {
    const DynOutputs& d = dyn_->last();
    const Vec3 pin = true_pin_mid();
    const double pin_h = -pin[2];
    const double pin_rad = std::hypot(pin[0], pin[1]);
    const double pin_alt_err = pin_h - 115.0;
    const FlightPhase ph = fsw_->telemetry().phase;

    // Chopsticks stay 32 deg open during approach, then close smoothly once alt_err < 1.5 m & lat_err < 0.8 m.
    const bool ready_to_close = !fsw_->telemetry().abort_active &&
                                (ph == FlightPhase::HoverSettle || ph == FlightPhase::PoweredApproach || ph == FlightPhase::Caught) &&
                                std::fabs(pin_alt_err) < 1.5 && pin_rad < 0.8;
    if (ready_to_close || chops_.engaged) {
        chops_.closing = true;
        chops_.angle_deg = std::max(0.0, chops_.angle_deg - 65.0 * dt);
    } else if (!chops_.closing) {
        chops_.angle_deg = std::min(32.0, chops_.angle_deg + 20.0 * dt);
    }

    // Pin cradle load detection triggers instantaneous MECO in the flight computer.
    const Vec3 xb = rotate(state_.q, vec3(1.0, 0.0, 0.0));
    const double tilt_deg = std::acos(std::clamp(-xb[2], -1.0, 1.0)) * kRad2Deg;
    const Vec3 pin_vel = state_.v + rotate(state_.q, cross(state_.w, vec3(vp_.pin_mid()[0] - mass_properties(vp_, state_.m).x_cg, 0.0, 0.0)));
    if (!chops_.engaged && !fsw_->telemetry().abort_active &&
        (ph == FlightPhase::HoverSettle || ph == FlightPhase::PoweredApproach) &&
        pin_alt_err <= 0.20 && pin_alt_err >= -0.80 && pin_rad < 1.2 && chops_.angle_deg < 4.0 && pin_vel[2] > -0.5) {
        chops_.engaged = true;
        chops_.catch_t = t_;
        summary_.caught = true;
        summary_.pin_radial_err = pin_rad;
        summary_.pin_alt_err = std::fabs(pin_alt_err);
        summary_.catch_vz = pin_vel[2];
        summary_.catch_tilt_deg = tilt_deg;
    }

    // Physical cradle support after catch so the ship rests cleanly in the chopsticks.
    dist_.external_force_ned = Vec3::zero();
    dist_.external_torque_body = Vec3::zero();
    if (chops_.engaged) {
        const double kp = 1.8e6, kd = 4.5e5;
        const Vec3 pin_err = vec3(0.0, 0.0, -115.0) - pin;
        dist_.external_force_ned = vec3(kp * pin_err[0] - kd * pin_vel[0],
                                        kp * pin_err[1] - kd * pin_vel[1],
                                        kp * pin_err[2] - kd * pin_vel[2] - state_.m * earth::kG0);
        const Quatd q_vert = Controller::attitude_from_thrust(vec3(0.0, 0.0, -1.0), vec3(0.0, -1.0, 0.0));
        const Vec3 eth = attitude_error(state_.q, q_vert);
        dist_.external_torque_body = eth * 8.0e6 - state_.w * 4.0e6;
    }

    // Preset 5: inject an Eastward lateral microburst above the 350 m catch gate so Starship
    // cleanly exceeds the 15 m lateral gate bound and executes an autonomous OffshoreDivert.
    if (cfg_.disp.induce_gate_offset && !fsw_->telemetry().abort_active && !chops_.engaged &&
        d.altitude < 450.0 && d.altitude > 345.0) {
        dist_.external_force_ned[1] += state_.m * 4.5;   // Eastward microburst away from tower
        dist_.external_force_ned[0] += state_.m * 1.2;   // Slight North push away from tower
    }

    // Metrics tracking.
    summary_.peak_qdot = std::max(summary_.peak_qdot, d.heat.q_conv);
    summary_.peak_qdyn = std::max(summary_.peak_qdyn, d.aero.q_dyn);
    summary_.peak_twall = std::max(summary_.peak_twall, d.heat.t_wall);
    summary_.peak_gload = std::max(summary_.peak_gload, d.gload);

    if (!recorded_2km_ && d.altitude <= 2000.0) {
        recorded_2km_ = true;
        summary_.horiz_range_at_2km = std::hypot(state_.p[0], state_.p[1]);
    }

    if (d.altitude < 2500.0) {
        const double clr = compute_tower_clearance(state_);
        if (clr < summary_.min_tower_clearance) summary_.min_tower_clearance = clr;
        if (clr < 0.0) summary_.tower_collision = true;
    }

    // Track discrete active engine count transitions (expected: 3 -> 2 -> 1 -> 0).
    const int n_eng = act_->active_engines();
    if (n_eng != last_eng_seq_) {
        summary_.engine_sequence.push_back(n_eng);
        last_eng_seq_ = n_eng;
    }

    // Check ocean splashdown (divert) or ground impact.
    const double h_tail = d.altitude - mass_properties(vp_, state_.m).x_cg * std::max(-xb[2], 0.0);
    if (!chops_.engaged && (ph == FlightPhase::SplashedDown || h_tail <= 0.0 || d.altitude <= 0.0)) {
        summary_.pin_radial_err = pin_rad;
        summary_.pin_alt_err = std::fabs(pin_alt_err);
        if (fsw_->telemetry().abort_active) {
            summary_.aborted = true;
            summary_.splash_vz = state_.v[2];
            summary_.splash_tilt_deg = tilt_deg;
            summary_.splash_east_m = state_.p[1];
            if (state_.v[2] < 5.0 && tilt_deg < 15.0) {
                summary_.splashed_down = true;
            } else {
                summary_.crashed = true;
            }
            done_ = true;
        } else {
            summary_.crashed = true;
            summary_.catch_vz = pin_vel[2];
            summary_.catch_tilt_deg = tilt_deg;
            done_ = true;
        }
    }

    if (chops_.engaged) {
        post_done_t_ += dt;
        if (post_done_t_ >= 1.5) done_ = true;
    }
    if (t_ >= cfg_.max_sim_time) done_ = true;
}

void Simulation::step_gnc_tick() {
    if (done_) return;

    // 5 ms GNC period split into {2 ms, 2 ms, 1 ms} RK4 steps (<= 2 ms, i.e., >= 500 Hz).
    constexpr double kSub[3] = {0.002, 0.002, 0.001};
    for (int i = 0; i < 3; ++i) {
        const double h = kSub[i];
        act_->step(h, t_, last_cmd_);
        const double alt = site_.altitude(state_.p);
        wind_->step(h, alt, norm(state_.v));
        dyn_->step(h, t_, state_, *act_, dist_);
        const DynOutputs& d = dyn_->last();
        sens_->accumulate(h, d.specific_force_body, state_.w);
        t_ += h;
        update_chopsticks_and_metrics(h);
        if (done_) break;
    }

    // Determine plasma blackout (natural ionization + optional Preset 4 extended window + manual B hotkey).
    const DynOutputs& d = dyn_->last();
    if (d.heat.blackout && forced_bo_start_ < 0.0 && cfg_.disp.forced_blackout_s > 0.0) {
        forced_bo_start_ = t_;
    }
    const bool preset_bo = (forced_bo_start_ >= 0.0) && (t_ - forced_bo_start_ < cfg_.disp.forced_blackout_s);
    const bool gps_blocked = d.heat.blackout || preset_bo || manual_blackout_;

    // Track blackout entry/exit statistics.
    if (gps_blocked && !in_blackout_) {
        in_blackout_ = true;
        bo_t_start_ = t_;
        if (summary_.blackout_entry_h == 0.0) {
            summary_.blackout_entry_h = d.altitude;
            summary_.blackout_entry_mach = d.aero.mach;
        }
    } else if (!gps_blocked && in_blackout_) {
        in_blackout_ = false;
        summary_.blackout_duration += (t_ - bo_t_start_);
        summary_.blackout_exit_h = d.altitude;
        summary_.blackout_exit_mach = d.aero.mach;
        summary_.ekf_err_blackout_exit = norm(fsw_->ekf().state().p - state_.p);
        summary_.raw_imu_err_blackout_exit = norm(fsw_->telemetry().raw_imu.p - state_.p);
    }

    // Sample sensors and invoke isolated 200 Hz flight computer.
    SensorTruth tr;
    tr.p = state_.p;
    tr.v = state_.v;
    tr.q = state_.q;
    tr.altitude = d.altitude;
    tr.mach = d.aero.mach;
    tr.plasma_blackout = gps_blocked;

    SensorFrame fr = sens_->sample(t_, tr, manual_blackout_);
    fr.pin_contact = chops_.engaged;
    fr.abort_cmd = manual_abort_;

    // Record LiDAR snap-in error 0.5 s after entering close-in tower LiDAR lock (< 260 m slant range).
    if (fr.lidar_new && fr.lidar_range < 260.0 && lidar_first_t_ < 0.0) lidar_first_t_ = t_;
    last_cmd_ = fsw_->step(fr);

    if (lidar_first_t_ >= 0.0 && !recorded_lidar_05s_ && t_ >= lidar_first_t_ + 0.5) {
        recorded_lidar_05s_ = true;
        summary_.ekf_err_lidar_05s = norm(fsw_->ekf().state().p - state_.p);
    }

    // Track 15-state NEES at 2 Hz.
    if (t_ >= next_log_t_) {
        NavState ntruth{state_.p, state_.v, state_.q, sens_->accel_bias(), sens_->gyro_bias()};
        const double nees = fsw_->ekf().nees(ntruth);
        if (std::isfinite(nees) && nees < 1e4) {
            nees_sum_ += nees;
            nees_cnt_++;
        }
        record_sample();
        const double log_dt = (d.altitude < 3000.0) ? 0.05 : 0.50;
        next_log_t_ = t_ + log_dt;
    }

    if (t_ >= next_trail_t_) {
        trail_.push_back(state_.p);
        if (trail_.size() > 1600) trail_.erase(trail_.begin(), trail_.begin() + 200);
        next_trail_t_ = t_ + ((d.altitude < 3000.0) ? 0.10 : 1.0);
    }

    // Update running summary fields.
    summary_.flight_time = t_;
    summary_.aborted = fsw_->telemetry().abort_active;
    summary_.bank_reversals = fsw_->telemetry().bank_reversals;
    summary_.scvx_replans = fsw_->telemetry().scvx_replans;
    summary_.propellant_used = (vp_.m_dry + (VehicleParams{}.m_wet - VehicleParams{}.m_dry)) - state_.m;
    summary_.mean_nees = nees_cnt_ > 0 ? nees_sum_ / nees_cnt_ : 0.0;
}

void Simulation::record_sample() {
    if (!cfg_.record_telemetry) return;
    const DynOutputs& d = dyn_->last();
    const FlightTelemetry& ft = fsw_->telemetry();
    const Vec3 pin = true_pin_mid();
    const Vec3 xb = rotate(state_.q, vec3(1.0, 0.0, 0.0));
    NavState ntruth{state_.p, state_.v, state_.q, sens_->accel_bias(), sens_->gyro_bias()};

    TelemetrySample s;
    s.t = t_;
    s.phase = ft.phase;
    s.alt = d.altitude;
    s.speed = d.speed;
    s.mach = d.aero.mach;
    s.q_dyn = d.aero.q_dyn;
    s.q_conv = d.heat.q_conv;
    s.t_wall = d.heat.t_wall;
    s.gload = d.gload;
    s.x = state_.p[0];
    s.y = state_.p[1];
    s.z = state_.p[2];
    s.vx = state_.v[0];
    s.vy = state_.v[1];
    s.vz = state_.v[2];
    s.mass = state_.m;
    s.tilt_deg = std::acos(std::clamp(-xb[2], -1.0, 1.0)) * kRad2Deg;
    s.alpha_deg = d.aero.alpha * kRad2Deg;
    s.bank_deg = ft.bank_cmd_deg;
    s.thrust_n = act_->total_thrust();
    s.active_engines = act_->active_engines();
    s.blackout = in_blackout_;
    s.lidar_locked = ft.lidar_locked;
    s.ekf_pos_err = norm(ft.nav.p - state_.p);
    s.ekf_pos_3sig = 3.0 * norm(ft.pos_sigma);
    s.raw_imu_err = norm(ft.raw_imu.p - state_.p);
    s.nees = fsw_->ekf().nees(ntruth);
    s.pin_rad_err = std::hypot(pin[0], pin[1]);
    s.pin_alt_err = (-pin[2]) - 115.0;
    s.tower_clearance = (d.altitude < 2500.0) ? compute_tower_clearance(state_) : d.altitude;
    s.chopstick_deg = chops_.angle_deg;
    s.range_to_go = ft.range_to_go;
    for (int i = 0; i < 4; ++i) s.flap_deg[i] = act_->flap_deg()[static_cast<std::size_t>(i)];
    log_.push_back(s);
}

SimSummary Simulation::run_to_completion() {
    while (!done_) step_gnc_tick();
    // Ensure final engine MECO (0) is recorded if caught.
    if (act_->active_engines() != last_eng_seq_) {
        summary_.engine_sequence.push_back(act_->active_engines());
        last_eng_seq_ = act_->active_engines();
    }
    return summary_;
}

bool Simulation::write_telemetry_csv(const std::string& path) const {
    const std::filesystem::path p(path);
    if (p.has_parent_path()) std::filesystem::create_directories(p.parent_path());
    std::ofstream f(path, std::ios::binary);
    if (!f) return false;
    f << "t,phase,alt,speed,mach,q_dyn,q_conv,t_wall,gload,x,y,z,vx,vy,vz,mass,tilt_deg,alpha_deg,bank_deg,"
         "thrust_n,active_engines,blackout,lidar_locked,ekf_pos_err,ekf_pos_3sig,raw_imu_err,nees,"
         "pin_rad_err,pin_alt_err,tower_clearance,chopstick_deg,range_to_go,flap0,flap1,flap2,flap3\n";
    f << std::fixed << std::setprecision(6);
    for (const auto& s : log_) {
        f << s.t << ',' << static_cast<int>(s.phase) << ',' << s.alt << ',' << s.speed << ',' << s.mach << ','
          << s.q_dyn << ',' << s.q_conv << ',' << s.t_wall << ',' << s.gload << ','
          << s.x << ',' << s.y << ',' << s.z << ',' << s.vx << ',' << s.vy << ',' << s.vz << ','
          << s.mass << ',' << s.tilt_deg << ',' << s.alpha_deg << ',' << s.bank_deg << ','
          << s.thrust_n << ',' << s.active_engines << ',' << (s.blackout ? 1 : 0) << ','
          << (s.lidar_locked ? 1 : 0) << ',' << s.ekf_pos_err << ',' << s.ekf_pos_3sig << ','
          << s.raw_imu_err << ',' << s.nees << ',' << s.pin_rad_err << ',' << s.pin_alt_err << ','
          << s.tower_clearance << ',' << s.chopstick_deg << ',' << s.range_to_go << ','
          << s.flap_deg[0] << ',' << s.flap_deg[1] << ',' << s.flap_deg[2] << ',' << s.flap_deg[3] << '\n';
    }
    return f.good();
}

std::vector<std::array<double, 2>> Simulation::extract_open_loop_bank() const {
    std::vector<std::array<double, 2>> prof;
    prof.reserve(log_.size());
    for (const auto& s : log_) {
        if (s.phase == FlightPhase::HypersonicEntry) {
            prof.push_back({s.t, s.bank_deg * kDeg2Rad});
        }
    }
    return prof;
}

}  // namespace gnc
