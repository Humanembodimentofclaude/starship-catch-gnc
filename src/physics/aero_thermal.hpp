#pragma once
// Atmosphere, winds, high-angle-of-attack belly-flop aerodynamics and stagnation heating.
#include <array>
#include <vector>
#include "math/linalg.hpp"
#include "math/rng.hpp"
#include "physics/vehicle.hpp"

namespace gnc {

struct AtmoState {
    double T;      // K
    double p;      // Pa
    double rho;    // kg/m^3
    double a;      // m/s
};

// US Standard Atmosphere 1976: seven geopotential layers to 86 km, log-linear tabulated
// extension (US76 reference values) from 86 km to 130 km.
AtmoState us76(double h_geometric);

class Atmosphere {
public:
    double density_scale = 1.0;  // Monte Carlo dispersion multiplier
    AtmoState at(double h) const {
        AtmoState s = us76(h);
        s.rho *= density_scale;
        return s;
    }
};

struct WindConfig {
    double jet_speed = 32.0;        // m/s peak, centred at 13 km
    double jet_dir_deg = 75.0;      // direction the air moves toward, deg from North
    double surface_speed = 4.0;     // m/s steady boundary-layer wind at 100 m
    double surface_dir_deg = 200.0;
    double shear_speed = 0.0;       // m/s, low-altitude tower shear layer amplitude
    double shear_dir_deg = 180.0;
    double shear_base = 60.0;       // m, shear layer lower edge
    double shear_top = 450.0;       // m, shear layer upper edge
    double turbulence_scale = 1.0;
};

// Jet stream + power-law surface wind + tower shear + Dryden (first-order) turbulence.
class WindField {
public:
    explicit WindField(const WindConfig& cfg = {}, std::uint64_t seed = 7);
    void configure(const WindConfig& cfg) { cfg_ = cfg; }
    const WindConfig& config() const { return cfg_; }
    void step(double dt, double h, double airspeed);   // advances turbulence filters
    Vec3 mean_wind(double h) const;                     // NED, m/s
    Vec3 wind(double h, double t) const;                // mean + turbulence + gust
    void inject_gust(double t0, double amplitude, double dir_deg, double duration = 6.0);
    Vec3 turbulence() const { return turb_; }

private:
    WindConfig cfg_;
    Rng rng_;
    Vec3 turb_ = Vec3::zero();
    double gust_t0_ = -1e9, gust_amp_ = 0.0, gust_dir_ = 0.0, gust_dur_ = 6.0;
};

// Aerodynamic coefficient tables on Mach [0, 25] x total AoA [0, 95] deg, bilinear.
class AeroTables {
public:
    AeroTables();
    void coeffs(double mach, double alpha_rad, double& cn, double& ca) const;
    double ca0(double mach) const;          // axial coefficient at zero AoA
    double cm_alpha(double mach) const;     // pitch stiffness at trim, 1/rad
    double flap_eff_mach(double mach) const;
    static constexpr int kNm = 15;
    static constexpr int kNa = 20;
    const std::array<double, kNm>& mach_grid() const { return mach_; }

private:
    std::array<double, kNm> mach_{};
    std::array<double, kNa> alpha_{};
    std::array<double, kNm * kNa> cn_{}, ca_{};
};

struct AeroInput {
    Vec3 v_air_body;     // vehicle velocity relative to air mass, body axes
    Vec3 omega_body;     // rad/s
    double rho;
    double a_sound;
    FlapVirtual flaps;   // degrees relative to nominal
    double flap_effectiveness = 1.0;
    double cd_scale = 1.0;
};

struct AeroOutput {
    Vec3 force_body = Vec3::zero();
    Vec3 moment_body = Vec3::zero();
    double q_dyn = 0.0, mach = 0.0, alpha = 0.0, phi = 0.0, beta = 0.0;
    double cl = 0.0, cd = 0.0;
};

struct AeroMomentCoeffs {
    double trim_alpha_deg = 72.0;
    double unstable_alpha_deg = 126.0;
    double tail_alpha_deg = 180.0;
    double cm_max = 0.25;
    double cm_delta = 0.12;    // per rad of virtual pitch flap
    double cl_delta = 0.035;
    double cn_delta = 0.05;
    double cl_phi = 0.02;
    double cn_beta = 0.08;
    double cm_q = -0.6, cl_p = -0.10, cn_r = -0.30;
};

class AeroModel {
public:
    AeroModel(const VehicleParams& vp) : vp_(vp) {}
    AeroOutput evaluate(const AeroInput& in) const;
    // Body-torque sensitivity per degree of each virtual flap channel (pitch, roll, yaw).
    Vec3 flap_torque_per_deg(double q_dyn, double mach, double alpha, int channel, double eff) const;
    const AeroTables& tables() const { return tables_; }
    AeroMomentCoeffs mc;

private:
    VehicleParams vp_;
    AeroTables tables_;
};

struct HeatingState {
    double q_conv = 0.0;     // W/m^2, Sutton-Graves stagnation convective flux
    double t_wall = 0.0;     // K, radiative-equilibrium wall temperature
    double plasma = 0.0;     // ionization proxy sqrt(rho) V^3.2
    bool blackout = false;
};

inline constexpr double kSuttonGravesK = 1.7415e-4;
inline constexpr double kStefanBoltzmann = 5.670374e-8;
inline constexpr double kEmissivity = 0.85;
// Calibrated against the nominal Preset 1 entry: S-band blackout from ~76 km / Mach 22 to ~42 km / Mach 11.
inline constexpr double kPlasmaCritical = 1.325e10;

HeatingState heating(double rho, double v, double nose_radius, double plasma_crit = kPlasmaCritical);

}  // namespace gnc
