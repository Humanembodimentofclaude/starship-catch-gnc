#include "physics/actuators.hpp"

#include <algorithm>
#include <cmath>

#include "math/geodesy.hpp"

namespace gnc {

namespace {
// Rate- and position-limited second-order servo, semi-implicit Euler.
void servo2(double& x, double& xd, double cmd, double wn, double zeta, double rate_max, double lo, double hi, double dt) {
    cmd = std::clamp(cmd, lo, hi);
    double acc = wn * wn * (cmd - x) - 2.0 * zeta * wn * xd;
    xd += acc * dt;
    xd = std::clamp(xd, -rate_max, rate_max);
    x += xd * dt;
    if (x < lo) { x = lo; xd = std::max(xd, 0.0); }
    if (x > hi) { x = hi; xd = std::min(xd, 0.0); }
}
}  // namespace

Actuators::Actuators(const VehicleParams& vp) : vp_(vp) { reset(); }

void Actuators::reset() {
    flap_pos_.fill(vp_.flap_nominal_deg);
    flap_rate_.fill(0.0);
    eng_ = {};
    failed_ = {false, false, false};
    rcs_out_ = Vec3::zero();
    rcs_phase_ = 0.0;
    events_.clear();
    last_count_ = 0;
}

void Actuators::step(double dt, double t, const ActuatorCommand& cmd) {
    for (std::size_t i = 0; i < 4; ++i) {
        const FlapGeom& g = vp_.flaps[i];
        servo2(flap_pos_[i], flap_rate_[i], cmd.flap_deg[i], vp_.flap_wn, vp_.flap_zeta, g.rate_dps, g.min_deg, g.max_deg, dt);
    }

    // Cold-gas RCS: 20 Hz pulse-width modulation, minimum impulse bit 10 ms.
    constexpr double kPeriod = 0.05, kMinOn = 0.010;
    if (rcs_phase_ <= 0.0) {
        for (int a = 0; a < 3; ++a) {
            double duty = std::clamp(std::fabs(cmd.rcs_torque[a]) / vp_.rcs_torque_max, 0.0, 1.0);
            if (duty * kPeriod < kMinOn) duty = (duty * kPeriod > 0.5 * kMinOn) ? kMinOn / kPeriod : 0.0;
            rcs_duty_[a] = std::copysign(duty, cmd.rcs_torque[a]);
        }
        rcs_phase_ = kPeriod;
    }
    const double elapsed = kPeriod - rcs_phase_;
    for (int a = 0; a < 3; ++a)
        rcs_out_[a] = (elapsed < std::fabs(rcs_duty_[a]) * kPeriod) ? std::copysign(vp_.rcs_torque_max, rcs_duty_[a]) : 0.0;
    rcs_phase_ -= dt;

    const double gmax = vp_.gimbal_max_deg * kDeg2Rad, grate = vp_.gimbal_rate_dps * kDeg2Rad;
    for (std::size_t i = 0; i < 3; ++i) {
        EngineState& e = eng_[i];
        const bool want = cmd.engine_on[i] && !failed_[i];
        if (want && !e.running) { e.running = true; e.spool = 0.0; e.throttle = std::clamp(cmd.throttle[i], vp_.throttle_min, 1.0); }
        if (!want && e.running) { e.running = false; e.spool = 0.0; e.throttle = 0.0; }  // shutdown is instantaneous (MECO)
        if (e.running) {
            e.spool = std::min(1.0, e.spool + dt / vp_.ignition_spool);
            const double tc = std::clamp(cmd.throttle[i], vp_.throttle_min, 1.0);
            e.throttle += (tc - e.throttle) * (1.0 - std::exp(-dt / vp_.throttle_tau));
        }
        servo2(e.gy, e.gy_rate, cmd.gimbal_y[i], vp_.gimbal_wn, vp_.gimbal_zeta, grate, -gmax, gmax, dt);
        servo2(e.gz, e.gz_rate, cmd.gimbal_z[i], vp_.gimbal_wn, vp_.gimbal_zeta, grate, -gmax, gmax, dt);
        e.thrust = e.running ? vp_.thrust_max * e.throttle * e.spool * e.spool : 0.0;
        e.dir_body = normalized(vec3(1.0, std::tan(e.gy), std::tan(e.gz)));
    }
    const int n = active_engines();
    if (n != last_count_) {
        events_.push_back({t, n});
        last_count_ = n;
    }
}

int Actuators::active_engines() const {
    int n = 0;
    for (const auto& e : eng_) n += e.running ? 1 : 0;
    return n;
}

double Actuators::total_thrust() const {
    double s = 0.0;
    for (const auto& e : eng_) s += e.thrust;
    return s;
}

double Actuators::mass_flow() const { return total_thrust() / (vp_.isp * earth::kG0); }

}  // namespace gnc
