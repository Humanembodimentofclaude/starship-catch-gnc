#pragma once
// DARE LQR attitude/translation controllers, fixed-gain PID baseline, and a redistributed
// weighted pseudo-inverse control allocator across 4 flaps, 3-axis cold-gas RCS, and 3 Raptor TVCs.
#include <array>
#include "math/linalg.hpp"
#include "math/quat.hpp"
#include "physics/actuators.hpp"
#include "physics/aero_thermal.hpp"
#include "physics/vehicle.hpp"

namespace gnc {

enum class ControllerMode { DareLqr, FixedPid };
enum class AttitudeRegime { Exo, Entry, BellyFlop, Powered };

struct AxisLqr {
    double kp = 0.0;
    double kv = 0.0;
    double residual = 0.0;
    int iterations = 0;
};

struct DareGainSet {
    AxisLqr att_exo;
    AxisLqr att_entry;
    AxisLqr att_belly;
    AxisLqr att_powered;
    AxisLqr pos_xy;
    AxisLqr pos_z;
};

struct AllocInput {
    Vec3 torque_cmd = Vec3::zero();    // desired body torque, N m
    double thrust_cmd = 0.0;           // desired total thrust magnitude, N
    std::array<bool, 3> engine_on{false, false, false};
    double q_dyn = 0.0;
    double mach = 0.0;
    double alpha = 0.0;
    double x_cg = 13.0;
    double flap_eff = 1.0;
    bool fold_flaps = false;           // fold flaps to streamline during vertical hover
};

struct AllocOutput {
    ActuatorCommand cmd;
    Vec3 torque_achieved = Vec3::zero();
    double flap_share = 0.0;
    double rcs_share = 0.0;
    double tvc_share = 0.0;
};

class Controller {
public:
    Controller(const VehicleParams& vp, ControllerMode mode = ControllerMode::DareLqr, double dt = 0.005);

    void reset();
    void set_mode(ControllerMode mode) { mode_ = mode; }
    ControllerMode mode() const { return mode_; }
    const DareGainSet& gains() const { return gains_; }
    const Vec3& pos_integral() const { return pos_int_; }

    // Desired body torque (N m) to track (q_des, w_des) using DARE LQR or fixed PID.
    // alpha_max_axis optionally bounds slew rate via the square-root braking curve to prevent overshoot.
    Vec3 attitude_torque(const Quatd& q_est, const Vec3& w_est, const Quatd& q_des, const Vec3& w_des,
                         const Vec3& inertia, AttitudeRegime regime, double dt, double max_rate = 0.65,
                         const Vec3& alpha_max_axis = vec3(10.0, 10.0, 10.0));

    // Desired total thrust vector in NED (N) to track powered descent reference (r_ref, v_ref, u_ref).
    Vec3 translation_thrust(const Vec3& r_est, const Vec3& v_est, const Vec3& r_ref, const Vec3& v_ref,
                            const Vec3& u_ref, double mass, double dt, bool use_integral, double max_tilt_rad,
                            double t_min, double t_max);

    // Weighted pseudo-inverse control allocator across 4 flaps + 3-axis RCS + 3 Raptor TVCs.
    AllocOutput allocate(const AllocInput& in) const;

    // Convenience: build desired body attitude from a thrust axis (NED) and a starboard (+y_B) hint.
    static Quatd attitude_from_thrust(const Vec3& thrust_dir_ned, const Vec3& y_hint_ned);

    // Convenience: build desired body attitude for entry/belly-flop given air-relative velocity (NED),
    // total angle of attack alpha, and signed bank angle sigma (+ lifts to right of velocity).
    static Quatd attitude_from_aero(const Vec3& v_air_ned, const Vec3& up_ned, double alpha, double bank);

    // Convenience: build desired body attitude for subsonic belly-flop given nose horizontal direction and alpha.
    static Quatd attitude_from_bellyflop(const Vec3& v_air_ned, const Vec3& nose_h_ned, double alpha);

private:
    static AxisLqr synthesize_1d(double dt, double q_pos, double q_vel, double r_u);

    VehicleParams vp_;
    AeroModel aero_;
    ControllerMode mode_;
    double dt_;
    DareGainSet gains_;
    Vec3 att_int_ = Vec3::zero();
    Vec3 pos_int_ = Vec3::zero();
};

}  // namespace gnc
