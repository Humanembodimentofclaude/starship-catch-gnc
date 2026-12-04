#pragma once
// Actuator command/state models: 2nd-order rate-limited flap servos, PWM cold-gas RCS,
// Raptor ignition spool, 1st-order throttle lag and 2nd-order rate-limited TVC gimbals.
#include <array>
#include <vector>
#include "math/linalg.hpp"
#include "physics/vehicle.hpp"

namespace gnc {

// Command interface produced by the flight computer.
struct ActuatorCommand {
    std::array<double, 4> flap_deg{45.0, 45.0, 45.0, 45.0};
    Vec3 rcs_torque = Vec3::zero();       // N m, body
    std::array<bool, 3> engine_on{false, false, false};
    std::array<double, 3> throttle{0.0, 0.0, 0.0};
    std::array<double, 3> gimbal_y{0.0, 0.0, 0.0};   // rad, thrust deflection toward +y_B
    std::array<double, 3> gimbal_z{0.0, 0.0, 0.0};   // rad, thrust deflection toward +z_B
};

struct EngineState {
    bool running = false;
    double spool = 0.0;       // 0..1 chamber-pressure build-up after ignition
    double throttle = 0.0;    // lagged throttle
    double gy = 0.0, gy_rate = 0.0, gz = 0.0, gz_rate = 0.0;
    double thrust = 0.0;      // N
    Vec3 dir_body = vec3(1.0, 0.0, 0.0);
};

struct EngineEvent {
    double t;
    int active_count;
};

class Actuators {
public:
    explicit Actuators(const VehicleParams& vp);
    void reset();
    void step(double dt, double t, const ActuatorCommand& cmd);

    const std::array<double, 4>& flap_deg() const { return flap_pos_; }
    const std::array<EngineState, 3>& engines() const { return eng_; }
    Vec3 rcs_torque() const { return rcs_out_; }
    int active_engines() const;
    double total_thrust() const;
    double mass_flow() const;     // kg/s
    const std::vector<EngineEvent>& engine_events() const { return events_; }
    void force_engine_failure(int idx) { failed_[static_cast<std::size_t>(idx)] = true; }
    void set_flap_effectiveness(double) {}

private:
    VehicleParams vp_;
    std::array<double, 4> flap_pos_{}, flap_rate_{};
    std::array<EngineState, 3> eng_{};
    std::array<bool, 3> failed_{false, false, false};
    Vec3 rcs_out_ = Vec3::zero();
    double rcs_phase_ = 0.0;
    Vec3 rcs_duty_ = Vec3::zero();
    std::vector<EngineEvent> events_;
    int last_count_ = 0;
};

}  // namespace gnc
