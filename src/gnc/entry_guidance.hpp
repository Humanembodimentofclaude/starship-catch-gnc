#pragma once
// Hypersonic entry guidance: numerical predictor-corrector (NPCG) on bank-angle magnitude
// with heading-error bank reversals, plus the subsonic belly-flop terminal steering law.
#include <array>
#include <vector>
#include "math/geodesy.hpp"
#include "math/linalg.hpp"
#include "physics/aero_thermal.hpp"
#include "physics/vehicle.hpp"

namespace gnc {

struct EntryGuidanceConfig {
    double sigma_min_deg = 8.0, sigma_max_deg = 82.0;
    double qdot_max = 1.15e6;     // W/m^2
    double qdyn_max = 16.0e3;     // Pa
    double h_final = 2000.0;      // m, terminal transition gate
    double bank_fade_top = 16000.0, bank_fade_bottom = 14000.0;
    double alpha_deg = 72.0;
    double rate_hz = 10.0;
    double brent_tol_deg = 0.05;
};

struct PredictResult {
    double range = 0.0;           // m ground range flown to h_final
    double peak_qdot = 0.0, peak_qdyn = 0.0;
    double tof = 0.0;
};

struct EntryCommand {
    double bank = 0.0;            // rad, signed (+ = lift to the right)
    double alpha = 72.0 * kDeg2Rad;
    double range_to_go = 0.0;
    double predicted_range = 0.0;
    double heading_error = 0.0;
    double deadband = 0.0;
    double density_ratio = 1.0;
    double peak_qdot = 0.0, peak_qdyn = 0.0;
    int reversals = 0;
    int brent_evals = 0;
    bool constraint_active = false;
};

class EntryGuidance {
public:
    EntryGuidance(const VehicleParams& vp, const earth::Site& site, const Vec3& target_ned,
                  const EntryGuidanceConfig& cfg = {});
    // p, v: navigated site-NED state; f_body_mag: measured specific force magnitude (density estimation).
    EntryCommand update(double t, const Vec3& p, const Vec3& v, double mass, double f_meas);
    PredictResult predict(double r, double V, double gamma, double bank_mag, double mass,
                          double lat = 25.9972 * earth::kDeg, double az = 78.0 * earth::kDeg) const;
    double range_to_target(const Vec3& p) const;
    double heading_error(const Vec3& p, const Vec3& v) const;
    const EntryCommand& last() const { return cmd_; }
    void set_open_loop_profile(const std::vector<std::array<double, 2>>* prof) { open_loop_ = prof; }

private:
    double rho_model(double h) const;
    void lift_drag(double mach, double& cl, double& cd) const;

    VehicleParams vp_;
    earth::Site site_;
    Vec3 target_;
    EntryGuidanceConfig cfg_;
    AeroTables tables_;
    std::vector<double> lnrho_, asound_;
    std::array<double, 64> cl_tab_{}, cd_tab_{};
    double next_t_ = -1.0;
    double next_mag_t_ = -1.0;
    double sign_ = 1.0;
    bool sign_init_ = false;
    double mag_ = 45.0 * kDeg2Rad;
    double k_rho_ = 1.0;
    EntryCommand cmd_;
    const std::vector<std::array<double, 2>>* open_loop_ = nullptr;
};

struct BellyFlopCommand {
    Vec3 lift_dir_h = vec3(1.0, 0.0, 0.0);   // horizontal unit vector the nose points along
    double alpha = 72.0 * kDeg2Rad;
    double heading = 0.0;
};

// Subsonic belly-flop steering toward a horizontal aim point. Above h_align the nose
// follows the required lift direction; below it the nose is locked to the flip heading
// and alpha modulates fore/aft glide, with a bounded heading offset for cross-track.
class BellyFlopSteering {
public:
    BellyFlopSteering(const VehicleParams& vp, const Vec3& aim_ned, double flip_heading);
    BellyFlopCommand update(const Vec3& p, const Vec3& v_air, double h, double rho, double mass);
    void set_aim(const Vec3& a) { aim_ = a; }
    const Vec3& aim() const { return aim_; }

private:
    double cl_sub(double alpha) const;
    VehicleParams vp_;
    AeroTables tables_;
    Vec3 aim_;
    double flip_heading_;
    double heading_ = 0.0;
    double alpha_filt_ = 72.0 * kDeg2Rad;
    bool init_ = false;
};

}  // namespace gnc
