#include "physics/dynamics.hpp"

#include <cmath>

namespace gnc {

Dynamics::Dynamics(const VehicleParams& vp, const earth::Site& site, const Atmosphere& atm, WindField* wind)
    : vp_(vp), site_(site), atm_(atm), wind_(wind), aero_(vp) {
    omega_e_ = site_.omega_ned();
    pole_ = site_.spin_axis_ned();
    center_ = site_.center_ned();
}

Dynamics::Deriv Dynamics::derivative(double t, const RigidState& s, const Actuators& act, const Disturbances& d,
                                     DynOutputs* out) const {
    const MassProps mp = mass_properties(vp_, s.m);
    const Vec3 rc = s.p - center_;
    const double rn = norm(rc);
    const double h = rn - earth::kRadius;
    const Mat3 R = dcm(s.q);

    Vec3 F = Vec3::zero(), M = Vec3::zero();
    DynOutputs o;
    o.altitude = h;
    o.speed = norm(s.v);
    if (h < 200000.0) {
        o.atmo = atm_.at(h);
        o.wind_ned = wind_ ? wind_->wind(h, t) : Vec3::zero();
        AeroInput ai;
        ai.v_air_body = transpose(R) * (s.v - o.wind_ned);
        ai.omega_body = s.w;
        ai.rho = o.atmo.rho;
        ai.a_sound = o.atmo.a;
        ai.flaps = flaps_to_virtual(act.flap_deg(), vp_.flap_nominal_deg);
        ai.flap_effectiveness = d.flap_effectiveness;
        ai.cd_scale = d.cd_scale;
        o.aero = aero_.evaluate(ai);
        F += o.aero.force_body;
        M += o.aero.moment_body;
        if (out) o.heat = heating(o.atmo.rho, norm(s.v - o.wind_ned), vp_.nose_radius);
    }
    const Vec3 cg = vec3(mp.x_cg, 0.0, 0.0);
    const bool has_prop = (s.m > vp_.m_dry + 0.5);
    if (has_prop) {
        for (std::size_t i = 0; i < 3; ++i) {
            const EngineState& e = act.engines()[i];
            if (e.thrust <= 0.0) continue;
            const Vec3 f = e.dir_body * e.thrust;
            F += f;
            M += cross(vp_.engines[i].pos - cg, f);
        }
    }
    M += act.rcs_torque() + d.external_torque_body;

    Deriv dd;
    const Vec3 f_body = F * (1.0 / s.m);
    const Vec3 g = earth::gravity_j2(rc, pole_);
    dd.dp = s.v;
    dd.dv = R * f_body + d.external_force_ned * (1.0 / s.m) + g - cross(omega_e_, s.v) * 2.0 -
            cross(omega_e_, cross(omega_e_, rc));
    const Vec3 w_rel = s.w - transpose(R) * omega_e_;
    const Quatd wq{0.0, w_rel[0], w_rel[1], w_rel[2]};
    const Quatd qd = s.q * wq;
    dd.dq = Quatd{0.5 * qd.w, 0.5 * qd.x, 0.5 * qd.y, 0.5 * qd.z};
    const Vec3& I = mp.inertia;
    const Vec3 Iw = vec3(I[0] * s.w[0], I[1] * s.w[1], I[2] * s.w[2]);
    const Vec3 rhs = M - cross(s.w, Iw);
    dd.dw = vec3(rhs[0] / I[0], rhs[1] / I[1], rhs[2] / I[2]);
    dd.dm = has_prop ? -act.mass_flow() : 0.0;
    if (out) {
        o.specific_force_body = f_body + transpose(R) * d.external_force_ned * (1.0 / s.m);
        o.gload = norm(o.specific_force_body) / earth::kG0;
        *out = o;
    }
    return dd;
}

void Dynamics::step(double dt, double t, RigidState& s, const Actuators& act, const Disturbances& d) {
    auto add = [](const RigidState& a, const Deriv& k, double h) {
        RigidState r = a;
        r.p += k.dp * h;
        r.v += k.dv * h;
        r.q = Quatd{a.q.w + k.dq.w * h, a.q.x + k.dq.x * h, a.q.y + k.dq.y * h, a.q.z + k.dq.z * h};
        r.w += k.dw * h;
        r.m += k.dm * h;
        return r;
    };
    const Deriv k1 = derivative(t, s, act, d, &last_);
    const Deriv k2 = derivative(t + 0.5 * dt, add(s, k1, 0.5 * dt), act, d, nullptr);
    const Deriv k3 = derivative(t + 0.5 * dt, add(s, k2, 0.5 * dt), act, d, nullptr);
    const Deriv k4 = derivative(t + dt, add(s, k3, dt), act, d, nullptr);
    const double c = dt / 6.0;
    s.p += (k1.dp + k2.dp * 2.0 + k3.dp * 2.0 + k4.dp) * c;
    s.v += (k1.dv + k2.dv * 2.0 + k3.dv * 2.0 + k4.dv) * c;
    s.q = normalize(Quatd{s.q.w + c * (k1.dq.w + 2.0 * k2.dq.w + 2.0 * k3.dq.w + k4.dq.w),
                          s.q.x + c * (k1.dq.x + 2.0 * k2.dq.x + 2.0 * k3.dq.x + k4.dq.x),
                          s.q.y + c * (k1.dq.y + 2.0 * k2.dq.y + 2.0 * k3.dq.y + k4.dq.y),
                          s.q.z + c * (k1.dq.z + 2.0 * k2.dq.z + 2.0 * k3.dq.z + k4.dq.z)});
    s.w += (k1.dw + k2.dw * 2.0 + k3.dw * 2.0 + k4.dw) * c;
    s.m += (k1.dm + 2.0 * k2.dm + 2.0 * k3.dm + k4.dm) * c;
}

DynOutputs Dynamics::evaluate(double t, const RigidState& s, const Actuators& act, const Disturbances& d) const {
    DynOutputs o;
    (void)derivative(t, s, act, d, &o);
    return o;
}

double Dynamics::jacobi_constant(const RigidState& s) const {
    // Rotating-frame energy integral for the axisymmetric J2 field: 0.5|v|^2 + U - 0.5|w x r|^2.
    const Vec3 rc = s.p - center_;
    const double r = norm(rc);
    const double z = dot(rc, pole_);
    const double U = -earth::kMu / r * (1.0 - earth::kJ2 * std::pow(earth::kRadius / r, 2) * 0.5 * (3.0 * z * z / (r * r) - 1.0));
    const Vec3 wr = cross(omega_e_, rc);
    return 0.5 * dot(s.v, s.v) + U - 0.5 * dot(wr, wr);
}

double Dynamics::polar_angular_momentum(const RigidState& s) const {
    const Vec3 rc = s.p - center_;
    const Vec3 vi = s.v + cross(omega_e_, rc);
    return dot(cross(rc, vi), pole_);
}

}  // namespace gnc
