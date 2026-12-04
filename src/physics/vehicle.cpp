#include "physics/vehicle.hpp"

#include <algorithm>
#include <cmath>

namespace gnc {

MassProps mass_properties(const VehicleParams& vp, double mass) {
    // Propellant fraction interpolates CG and inertia linearly between dry and wet loading.
    const double f = std::clamp((mass - vp.m_dry) / (vp.m_wet - vp.m_dry), 0.0, 1.0);
    const double scale = mass / (vp.m_dry + f * (vp.m_wet - vp.m_dry));
    MassProps mp;
    mp.mass = mass;
    mp.x_cg = vp.x_cg_dry + f * (vp.x_cg_wet - vp.x_cg_dry);
    mp.inertia = (vp.inertia_dry * (1.0 - f) + vp.inertia_wet * f) * scale;
    return mp;
}

FlapVirtual flaps_to_virtual(const std::array<double, 4>& d, double nominal) {
    const double fl = d[FL_LEFT] - nominal, fr = d[FL_RIGHT] - nominal;
    const double al = d[AFT_LEFT] - nominal, ar = d[AFT_RIGHT] - nominal;
    FlapVirtual v;
    v.pitch = 0.5 * (fl + fr) - 0.5 * (al + ar);
    v.roll = 0.5 * ((fl + al) - (fr + ar));
    v.yaw = 0.5 * ((fl - fr) - (al - ar));
    v.collective = 0.25 * (fl + fr + al + ar);
    return v;
}

std::array<double, 4> virtual_to_flaps(const FlapVirtual& v, double nominal) {
    // Exact inverse of flaps_to_virtual.
    std::array<double, 4> d{};
    d[FL_LEFT] = nominal + v.collective + 0.5 * v.pitch + 0.5 * v.roll + 0.5 * v.yaw;
    d[FL_RIGHT] = nominal + v.collective + 0.5 * v.pitch - 0.5 * v.roll - 0.5 * v.yaw;
    d[AFT_LEFT] = nominal + v.collective - 0.5 * v.pitch + 0.5 * v.roll - 0.5 * v.yaw;
    d[AFT_RIGHT] = nominal + v.collective - 0.5 * v.pitch - 0.5 * v.roll + 0.5 * v.yaw;
    return d;
}

Vec3 thrust_axis_through_cg(const VehicleParams& vp, double x_cg, const std::array<bool, 3>& active) {
    Vec3 c = Vec3::zero();
    int n = 0;
    for (int i = 0; i < 3; ++i)
        if (active[static_cast<std::size_t>(i)]) { c += vp.engines[static_cast<std::size_t>(i)].pos; ++n; }
    if (n == 0) return vec3(1.0, 0.0, 0.0);
    c = c * (1.0 / n);
    return normalized(vec3(x_cg, 0.0, 0.0) - c);
}

}  // namespace gnc
