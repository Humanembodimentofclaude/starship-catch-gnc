#pragma once
// 6-DOF rigid-body equations of motion in the Earth-fixed site NED frame.
//   p_dot = v
//   v_dot = R_NB f_B + g_J2(r_c) - 2 w_E x v - w_E x (w_E x r_c)
//   q_dot = 0.5 q (x) [0, w_IB - R_NB^T w_E]
//   w_dot = I^-1 (M - w x I w)       (inertial body rate, principal axes)
//   m_dot = -sum T_i / (Isp g0)
// Integrated with classical RK4 at 500 Hz; actuator and turbulence states are held over a step.
#define STARSHIP_DYNAMICS_HPP 1

#include "math/geodesy.hpp"
#include "math/quat.hpp"
#include "physics/actuators.hpp"
#include "physics/aero_thermal.hpp"
#include "physics/vehicle.hpp"

namespace gnc {

struct RigidState {
    Vec3 p = Vec3::zero();     // m, site NED
    Vec3 v = Vec3::zero();     // m/s, relative to rotating Earth, NED axes
    Quatd q;                   // body -> NED
    Vec3 w = Vec3::zero();     // rad/s, inertial body rate in body axes
    double m = 122000.0;
};

struct DynOutputs {
    AeroOutput aero;
    HeatingState heat;
    AtmoState atmo{};
    Vec3 specific_force_body = Vec3::zero();
    Vec3 wind_ned = Vec3::zero();
    double altitude = 0.0;
    double speed = 0.0;
    double gload = 0.0;
};

struct Disturbances {
    double flap_effectiveness = 1.0;
    double cd_scale = 1.0;
    Vec3 external_force_ned = Vec3::zero();   // chopstick reaction etc.
    Vec3 external_torque_body = Vec3::zero();
};

class Dynamics {
public:
    Dynamics(const VehicleParams& vp, const earth::Site& site, const Atmosphere& atm, WindField* wind);

    void step(double dt, double t, RigidState& s, const Actuators& act, const Disturbances& d);
    DynOutputs evaluate(double t, const RigidState& s, const Actuators& act, const Disturbances& d) const;
    const DynOutputs& last() const { return last_; }
    const AeroModel& aero() const { return aero_; }
    const earth::Site& site() const { return site_; }
    Atmosphere& atmosphere() { return atm_; }
    const VehicleParams& vehicle() const { return vp_; }

    // Jacobi integral of the rotating frame and inertial polar angular momentum (vacuum checks).
    double jacobi_constant(const RigidState& s) const;
    double polar_angular_momentum(const RigidState& s) const;

private:
    struct Deriv {
        Vec3 dp, dv;
        Quatd dq;
        Vec3 dw;
        double dm;
    };
    Deriv derivative(double t, const RigidState& s, const Actuators& act, const Disturbances& d, DynOutputs* out) const;

    VehicleParams vp_;
    earth::Site site_;
    Atmosphere atm_;
    WindField* wind_;
    AeroModel aero_;
    Vec3 omega_e_, pole_, center_;
    DynOutputs last_;
};

}  // namespace gnc
