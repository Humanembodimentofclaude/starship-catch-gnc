#pragma once
// Closed-loop 6-DOF simulation harness: 500 Hz RK4 dynamics + 200 Hz isolated flight software,
// Presets 1-5, Mechazilla chopstick kinematics, tower clearance monitoring, and CSV logging.
#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>
#include "gnc/flight_computer.hpp"
#include "math/geodesy.hpp"
#include "physics/actuators.hpp"
#include "physics/aero_thermal.hpp"
#include "physics/dynamics.hpp"
#include "physics/vehicle.hpp"
#include "sensors/sensor_suite.hpp"

namespace gnc {

enum class PresetId {
    NominalCatch = 1,
    CrossrangeDivert = 2,
    TowerWindShear = 3,
    ExtendedBlackout = 4,
    CatchGateAbort = 5
};

const char* preset_name(PresetId id);

struct SimDispersion {
    double d_gamma_deg = 0.0;        // entry flight-path angle offset, deg
    double d_azimuth_deg = 0.0;      // entry heading azimuth offset, deg
    double rho_scale = 1.0;          // atmospheric density multiplier
    double dry_mass_scale = 1.0;     // dry mass multiplier
    double flap_eff_scale = 1.0;     // flap effectiveness multiplier
    double cd_scale = 1.0;
    double shear_speed = 0.0;        // coastal wind shear amplitude, m/s
    double shear_dir_deg = 90.0;
    double crossrange_km = 0.0;      // initial lateral offset from nominal track, km
    double forced_blackout_s = 0.0;  // extended GPS blackout duration starting at natural blackout onset
    bool induce_gate_offset = false; // Preset 5: lateral disturbance triggering h=350 m post-flip gate violation
};

struct SimConfig {
    PresetId preset = PresetId::NominalCatch;
    GuidanceMode mode = GuidanceMode::ClosedLoopScvx;
    std::uint64_t seed = 42;
    SimDispersion disp;
    bool record_telemetry = true;
    bool start_at_terminal = false;  // optional fast start at h = 2,400 m for rapid terminal tests
    double max_sim_time = 2200.0;
    const std::vector<std::array<double, 2>>* open_loop_bank = nullptr;
};

struct TelemetrySample {
    double t = 0.0;
    FlightPhase phase = FlightPhase::HypersonicEntry;
    double alt = 0.0, speed = 0.0, mach = 0.0;
    double q_dyn = 0.0, q_conv = 0.0, t_wall = 0.0, gload = 0.0;
    double x = 0.0, y = 0.0, z = 0.0;
    double vx = 0.0, vy = 0.0, vz = 0.0;
    double mass = 0.0, tilt_deg = 0.0, alpha_deg = 0.0, bank_deg = 0.0;
    double thrust_n = 0.0;
    int active_engines = 0;
    bool blackout = false, lidar_locked = false;
    double ekf_pos_err = 0.0, ekf_pos_3sig = 0.0, raw_imu_err = 0.0, nees = 0.0;
    double pin_rad_err = 0.0, pin_alt_err = 0.0, tower_clearance = 0.0;
    double chopstick_deg = 32.0;
    double range_to_go = 0.0;
    double flap_deg[4]{45.0, 45.0, 45.0, 45.0};
};

struct SimSummary {
    PresetId preset = PresetId::NominalCatch;
    GuidanceMode mode = GuidanceMode::ClosedLoopScvx;
    std::uint64_t seed = 0;
    bool caught = false;
    bool splashed_down = false;
    bool aborted = false;
    bool crashed = false;
    bool tower_collision = false;
    double flight_time = 0.0;
    double min_tower_clearance = 1e9;
    double pin_radial_err = 1e9;
    double pin_alt_err = 1e9;
    double catch_vz = 0.0;
    double catch_tilt_deg = 0.0;
    double splash_vz = 0.0;
    double splash_tilt_deg = 0.0;
    double splash_east_m = 0.0;
    double peak_qdot = 0.0;
    double peak_qdyn = 0.0;
    double peak_twall = 0.0;
    double peak_gload = 0.0;
    double horiz_range_at_2km = 1e9;
    double blackout_duration = 0.0;
    double blackout_entry_h = 0.0, blackout_entry_mach = 0.0;
    double blackout_exit_h = 0.0, blackout_exit_mach = 0.0;
    double ekf_err_blackout_exit = 0.0;
    double raw_imu_err_blackout_exit = 0.0;
    double ekf_err_lidar_05s = 0.0;
    double mean_nees = 0.0;
    int bank_reversals = 0;
    int scvx_replans = 0;
    double propellant_used = 0.0;
    std::vector<int> engine_sequence;
};

struct ChopstickState {
    double angle_deg = 32.0;         // 32 deg open -> 0 deg closed (9.3 m parallel separation)
    bool closing = false;
    bool engaged = false;
    double catch_t = -1.0;
};

SimConfig make_preset_config(PresetId id, std::uint64_t seed = 42, GuidanceMode mode = GuidanceMode::ClosedLoopScvx);

class Simulation {
public:
    explicit Simulation(const SimConfig& cfg);

    void reset(const SimConfig& cfg);
    void step_gnc_tick();                      // advances 5 ms (500 Hz RK4 physics + 200 Hz FSW)
    SimSummary run_to_completion();

    // Live interactive fault injection (GUI hotkeys).
    void toggle_forced_blackout() { manual_blackout_ = !manual_blackout_; }
    void inject_coastal_gust();
    void trigger_manual_abort() { manual_abort_ = true; }
    bool forced_blackout() const { return manual_blackout_; }
    bool finished() const { return done_; }

    double time() const { return t_; }
    const SimConfig& config() const { return cfg_; }
    const RigidState& truth() const { return state_; }
    const DynOutputs& dyn_out() const { return dyn_->last(); }
    const Actuators& actuators() const { return *act_; }
    const FlightComputer& fsw() const { return *fsw_; }
    const SensorSuite& sensors() const { return *sens_; }
    const ChopstickState& chopsticks() const { return chops_; }
    const earth::Site& site() const { return site_; }
    const VehicleParams& vehicle() const { return vp_; }
    const SimSummary& summary() const { return summary_; }
    const std::vector<TelemetrySample>& telemetry() const { return log_; }
    const std::vector<Vec3>& trail() const { return trail_; }

    Vec3 true_pin_mid() const;
    double compute_tower_clearance(const RigidState& s) const;

    bool write_telemetry_csv(const std::string& path) const;
    std::vector<std::array<double, 2>> extract_open_loop_bank() const;

private:
    void init_entry_state(RigidState& s0, NavState& x0, Mat15& P0) const;
    void update_chopsticks_and_metrics(double dt);
    void record_sample();

    SimConfig cfg_;
    VehicleParams vp_;
    earth::Site site_;
    Atmosphere atm_;
    std::unique_ptr<WindField> wind_;
    std::unique_ptr<Dynamics> dyn_;
    std::unique_ptr<Actuators> act_;
    std::unique_ptr<SensorSuite> sens_;
    std::unique_ptr<FlightComputer> fsw_;

    RigidState state_;
    ActuatorCommand last_cmd_;
    Disturbances dist_;
    ChopstickState chops_;

    double t_ = 0.0;
    bool done_ = false;
    bool manual_blackout_ = false;
    bool manual_abort_ = false;
    double forced_bo_start_ = -1.0;
    bool in_blackout_ = false;
    double bo_t_start_ = -1.0;
    double lidar_first_t_ = -1.0;
    bool recorded_lidar_05s_ = false;
    bool recorded_2km_ = false;
    double next_log_t_ = 0.0;
    double next_trail_t_ = 0.0;
    double nees_sum_ = 0.0;
    int nees_cnt_ = 0;
    double post_done_t_ = 0.0;
    int last_eng_seq_ = 0;

    SimSummary summary_;
    std::vector<TelemetrySample> log_;
    std::vector<Vec3> trail_;
};

}  // namespace gnc
