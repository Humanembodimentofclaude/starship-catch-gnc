#pragma once
// 200 Hz isolated flight software: consumes SensorFrame packets only and emits ActuatorCommand.
// Keeps zero dependency on physics/dynamics.hpp.

#include <array>
#include <numbers>
#include <vector>
#include "gnc/controller.hpp"
#include "gnc/entry_guidance.hpp"
#include "gnc/es_ekf.hpp"
#include "gnc/scvx_flip.hpp"
#include "math/geodesy.hpp"
#include "math/linalg.hpp"
#include "math/quat.hpp"
#include "physics/actuators.hpp"
#include "physics/vehicle.hpp"
#include "sensors/sensor_suite.hpp"

namespace gnc {

enum class FlightPhase {
    HypersonicEntry,
    BellyFlop,
    PoweredFlip,
    PoweredApproach,
    HoverSettle,
    OffshoreDivert,
    Caught,
    SplashedDown
};

const char* phase_name(FlightPhase p);

enum class GuidanceMode { ClosedLoopScvx, OpenLoopPid };

struct FlightConfig {
    GuidanceMode mode = GuidanceMode::ClosedLoopScvx;
    Vec3 catch_pin_ned = vec3(0.0, 0.0, -115.0);
    Vec3 tower_ned = vec3(-18.0, 0.0, 0.0);
    Vec3 flip_aim_ned = vec3(80.0, 0.0, 0.0);      // belly-flop aim North of tower; matches 3-2-1 flip braking arc
    double flip_heading_rad = std::numbers::pi;    // nose South (-x_NED), pins aligned East-West (y_B = West)
    double h_flip_nom = 780.0;
    double h_post_flip_gate = 350.0;
    double gate_max_lat_err = 15.0;
    double gate_max_tilt_deg = 12.0;
    double divert_east_m = 450.0;
    double h_switch_1eng = 12.0;                   // m above catch altitude for final 1-engine settle
    double settle_vz = 0.35;                       // m/s downward settle speed at pin contact
    double dt = 0.005;                             // 200 Hz
    double scvx_replan_hz = 5.0;
    double m0_est = 122000.0;
    EkfConfig ekf_cfg;
    SensorConfig sensor_cfg;
    EntryGuidanceConfig entry_cfg;
    ScvxConfig scvx_cfg;
    const std::vector<std::array<double, 2>>* open_loop_bank = nullptr;
};

struct FlightTelemetry {
    double t = 0.0;
    FlightPhase phase = FlightPhase::HypersonicEntry;
    NavState nav;
    NavState raw_imu;
    Vec3 pos_sigma = Vec3::zero();
    Vec3 vel_sigma = Vec3::zero();
    Vec3 att_sigma = Vec3::zero();
    double mass_est = 122000.0;
    double alt_est = 0.0;
    double speed_est = 0.0;
    double mach_est = 0.0;
    double q_dyn_est = 0.0;
    double q_conv_est = 0.0;
    double bank_cmd_deg = 0.0;
    double alpha_cmd_deg = 72.0;
    double range_to_go = 0.0;
    double heading_err_deg = 0.0;
    int bank_reversals = 0;
    int active_engines = 0;
    std::array<bool, 3> engine_cmd{false, false, false};
    std::array<double, 3> throttle_cmd{0.0, 0.0, 0.0};
    std::array<double, 4> flap_cmd{45.0, 45.0, 45.0, 45.0};
    double tilt_deg = 0.0;
    double pin_radial_err = 0.0;
    double pin_alt_err = 0.0;
    bool gps_blackout = false;
    bool lidar_locked = false;
    bool abort_active = false;
    bool gate_checked = false;
    bool scvx_valid = false;
    int scvx_replans = 0;
    double scvx_solve_ms = 0.0;
    double scvx_kkt_prim = 0.0;
    double scvx_kkt_dual = 0.0;
    double flap_share = 0.0, rcs_share = 0.0, tvc_share = 0.0;
};

class FlightComputer {
public:
    FlightComputer(const VehicleParams& vp, const earth::Site& site, const FlightConfig& cfg);

    void init(const NavState& x0, const Mat15& P0, double m0_est);
    ActuatorCommand step(const SensorFrame& frame);

    const FlightTelemetry& telemetry() const { return telem_; }
    const EsEkf& ekf() const { return ekf_; }
    const Controller& controller() const { return ctrl_; }
    const ScvxSolution& scvx_plan() const { return plan_; }
    const std::vector<Vec3>& planned_path() const { return plan_.r; }
    bool has_plan() const { return plan_.valid && !plan_.r.empty(); }

private:
    double compute_h_flip(double vz_down, double horiz_dist) const;
    void propagate_raw_imu(const ImuSample& imu);
    void trigger_divert(double t);
    void run_scvx_replan(double t, bool initial);
    Vec3 cg_target_for_pins(const Quatd& q_des, double x_cg) const;
    ActuatorCommand step_open_loop_powered(double t, const NavState& x, double h, double rho, double a_sound);

    VehicleParams vp_;
    earth::Site site_;
    FlightConfig cfg_;
    EsEkf ekf_;
    EntryGuidance entry_;
    BellyFlopSteering belly_;
    ScvxFlip scvx_;
    Controller ctrl_;

    FlightPhase phase_ = FlightPhase::HypersonicEntry;
    NavState raw_imu_;
    double mass_est_ = 122000.0;
    double last_gps_t_ = 0.0;
    double last_lidar_t_ = -1e9;
    double bank_slewed_ = 0.0;
    Vec3 pin_off_filt_ = vec3(0.0, 0.0, -24.5);
    double next_belly_t_ = -1.0;
    BellyFlopCommand belly_cmd_;

    ScvxSolution plan_;
    double plan_t0_ = 0.0;
    double next_replan_t_ = 0.0;
    double powered_t0_ = 0.0;
    double eng2_t0_ = 0.0;
    std::array<bool, 3> eng_mask_{false, false, false};
    int eng_count_ = 0;

    bool gate_checked_ = false;
    bool abort_active_ = false;
    bool flare_active_ = false;
    double flare_t0_ = 0.0;
    double hold_t0_ = -1.0;
    double z_flare_ref_ = 0.0;
    Vec3 divert_target_ = vec3(40.0, 450.0, -15.0);

    FlightTelemetry telem_;
};

}  // namespace gnc
