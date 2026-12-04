#pragma once
// Successive convexification (SCvx) for the free-final-time powered flip and tower catch.
// Scaled 3-DOF variable-mass dynamics in dilated time tau in [0, 1]:
//   dr/dtau = sigma v,  dv/dtau = sigma (u/m + g + a_drag),  dm/dtau = -sigma alpha_m |u|
// Each iteration linearizes about the previous iterate with Dual<double, 10> Jacobians,
// discretizes exactly with first-order-hold controls, adds L1-penalized virtual control
// nu_k on the dynamics and a trust-region penalty, and solves the convex QP with the ADMM solver.
#include <array>
#include <vector>
#include "math/linalg.hpp"
#include "math/qp_solver.hpp"
#include "physics/vehicle.hpp"

namespace gnc {

struct ScvxConfig {
    int nodes = 25;
    double cone_flip_deg = 65.0;
    double cone_final_deg = 8.0;
    double x_keepout = -4.5;          // m NED: tower face (-12.5) + hull radius (4.5) + 3.5 m margin
    double length = 50.3;
    double cda = 60.0;                // m^2, effective drag area for the powered phase
    double throttle_lo = 0.42, throttle_hi = 0.95;   // planning margins inside 0.40..1.00
    double slew_rate = 5.5e6;         // N/s, accommodates 90 deg 3-engine flip & 3-2-1 shutdowns
    double w_mass = 1.0, w_time = 0.14, w_vc = 1500.0, w_keepout = 600.0, w_smooth = 0.04;
    double w_tr_init = 0.5, w_tr_min = 1e-3, w_tr_max = 1e4;
    int max_iterations = 15;
    double qp_eps = 4e-5;
    int qp_max_iter = 1000;
};

struct ScvxSpec {
    Vec3 r0, v0;              // m, m/s site NED
    double m0;                // kg
    Vec3 rf, vf;              // terminal CG position / velocity
    double x_cg;              // m from tail, for keep-out swing geometry
    Vec3 thrust_dir0;         // current thrust axis (NED unit), pins the first node's direction
    bool pin_initial_dir = true;
    Vec3 thrust_dir_f = vec3(0.0, 0.0, -1.0);   // terminal thrust axis (NED unit)
    bool pin_final_dir = true;
    int engines_now = 3;
    bool catch_mode = true;   // tower keep-out + 3-2-1 schedule; false = offshore divert on 1 engine
    double rho = 1.15;
    double h_switch_1eng = 12.0;   // m above terminal CG height for the 2 -> 1 shutdown
    double m_min = 99000.0;
};

struct ScvxSolution {
    bool valid = false;
    bool converged = false;
    int iterations = 0;
    int qp_iterations = 0;
    double tf = 0.0;                 // s
    double vc_l1 = 0.0;              // sum |nu| (scaled)
    double max_defect = 0.0;         // m, position defect of the nonlinear propagation
    double kkt_prim = 0.0, kkt_dual = 0.0;
    double cost = 0.0;
    double solve_ms = 0.0;
    std::vector<Vec3> r, v, u;       // SI, per node
    std::vector<double> m;
    std::vector<int> engines;

    void sample(double t, Vec3& r_out, Vec3& v_out, Vec3& u_out, double& m_out) const;
    int engines_at(double t) const;
};

class ScvxFlip {
public:
    ScvxFlip(const VehicleParams& vp, const ScvxConfig& cfg = {});
    ScvxSolution solve(const ScvxSpec& spec, const ScvxSolution* warm, int max_iterations = -1,
                       int qp_max_iter = -1) const;
    ScvxSolution initial_guess(const ScvxSpec& spec) const;
    ScvxSolution resample(const ScvxSolution& s, double elapsed, const ScvxSpec& spec) const;
    const ScvxConfig& config() const { return cfg_; }

private:
    VehicleParams vp_;
    ScvxConfig cfg_;
};

}  // namespace gnc
