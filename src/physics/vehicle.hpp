#pragma once
// Starship upper-stage geometry and mass properties. Body frame B: origin at the tail
// centre, +x along the nose centreline, +y starboard, +z belly (windward heat shield).
#include <array>
#include "math/linalg.hpp"

namespace gnc {

inline constexpr double kDeg2Rad = 0.017453292519943295;
inline constexpr double kRad2Deg = 57.29577951308232;

enum FlapId { FL_LEFT = 0, FL_RIGHT = 1, AFT_LEFT = 2, AFT_RIGHT = 3 };

struct FlapGeom {
    Vec3 hinge;          // m, body frame
    double area;         // m^2
    double min_deg, max_deg, rate_dps;
};

struct EngineGeom {
    Vec3 pos;            // gimbal pivot, m, body frame
};

struct VehicleParams {
    double length = 50.3;
    double diameter = 9.0;
    double s_ref = 50.3 * 9.0;     // belly planform, 452.7 m^2
    double l_ref = 50.3;
    double nose_radius = 1.20;

    double m_wet = 122000.0;
    double m_dry = 100000.0;
    double x_cg_dry = 14.2;
    double x_cg_wet = 12.1;
    Vec3 inertia_dry = vec3(1.70e6, 1.85e7, 1.85e7);   // kg m^2 about CG
    Vec3 inertia_wet = vec3(1.92e6, 1.96e7, 1.96e7);

    std::array<FlapGeom, 4> flaps{{
        {vec3(42.5, -4.6, 0.0), 7.5, 0.0, 90.0, 35.0},
        {vec3(42.5, 4.6, 0.0), 7.5, 0.0, 90.0, 35.0},
        {vec3(4.0, -5.2, 0.0), 12.5, 0.0, 90.0, 35.0},
        {vec3(4.0, 5.2, 0.0), 12.5, 0.0, 90.0, 35.0},
    }};
    double flap_nominal_deg = 45.0;
    double flap_wn = 18.0;          // rad/s, servo natural frequency
    double flap_zeta = 0.8;

    double rcs_x = 44.0;
    double rcs_torque_max = 45.0e3; // N m per axis
    double rcs_q_threshold = 300.0; // Pa

    // Three sea-level Raptors on a 1.15 m radius: E1 on the belly (+z) side, E2/E3 at +-120 deg.
    std::array<EngineGeom, 3> engines{{
        {vec3(0.5, 0.0, 1.15)},
        {vec3(0.5, 0.9959292143521045, -0.575)},
        {vec3(0.5, -0.9959292143521045, -0.575)},
    }};
    double thrust_max = 2.25e6;     // N per engine
    double throttle_min = 0.40;
    double isp = 330.0;             // s
    double gimbal_max_deg = 15.0;
    double gimbal_rate_dps = 25.0;
    double gimbal_wn = 25.0;        // rad/s
    double gimbal_zeta = 0.75;
    double throttle_tau = 0.08;     // s
    double ignition_spool = 0.6;    // s, chamber pressure rise to commanded throttle

    Vec3 pin_left = vec3(38.5, -4.75, 0.0);
    Vec3 pin_right = vec3(38.5, 4.75, 0.0);
    Vec3 pin_mid() const { return vec3(38.5, 0.0, 0.0); }
};

struct MassProps {
    double mass;
    double x_cg;
    Vec3 inertia;  // principal moments about CG
};

MassProps mass_properties(const VehicleParams& vp, double mass);

// Flap mixing between the four physical deflections and virtual channels
// (pitch, roll, yaw, collective), all in degrees relative to the 45 deg nominal.
struct FlapVirtual {
    double pitch = 0.0, roll = 0.0, yaw = 0.0, collective = 0.0;
};
FlapVirtual flaps_to_virtual(const std::array<double, 4>& deg, double nominal);
std::array<double, 4> virtual_to_flaps(const FlapVirtual& v, double nominal);

// Unit thrust direction (body) for a set of active engines whose combined thrust line
// passes through the CG; used to trim gimbal against the offset single/dual engine case.
Vec3 thrust_axis_through_cg(const VehicleParams& vp, double x_cg, const std::array<bool, 3>& active);

}  // namespace gnc
