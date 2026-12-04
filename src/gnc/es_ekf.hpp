#pragma once
// 15-state error-state EKF in the Earth-fixed site NED frame.
//   nominal x = {p, v, q_NB, b_a, b_g},   error dx = [dp, dv, dtheta_B, db_a, db_g]
//   true q = q_hat (x) exp(dtheta)   (right/body-frame attitude error)
// The discrete transition Phi_k is the exact Jacobian of the strapdown mechanization step,
// obtained by propagating Dual<double, 15>-seeded errors through it (includes Coriolis,
// centrifugal gradient and J2 gravity gradient). Updates use the Joseph form and a
// chi-square innovation gate.
#include "math/linalg.hpp"
#include "math/quat.hpp"
#include "sensors/sensor_suite.hpp"

namespace gnc {

struct NavState {
    Vec3 p = Vec3::zero();
    Vec3 v = Vec3::zero();
    Quatd q;
    Vec3 ba = Vec3::zero();
    Vec3 bg = Vec3::zero();
};

using Mat15 = Mat<15, 15>;
using Vec15 = Vec<15>;

struct EkfConfig {
    double sigma_a = 0.015, sigma_g = 1.2e-4, sigma_ba = 8e-5, sigma_bg = 1.5e-6;
    double gate_p_1 = 15.13, gate_p_3 = 21.11, gate_p_6 = 27.86;  // chi-square, P = 0.9999
    int max_consecutive_rejects = 10;
};

class EsEkf {
public:
    EsEkf() = default;
    void init(const NavState& x0, const Mat15& P0, const EkfConfig& cfg = {});
    void propagate(const ImuSample& imu);

    bool update_gps(const Vec3& p, const Vec3& v, double sxy, double sz, double sv);
    bool update_baro(double h, double sigma);
    bool update_lidar(const Vec3& p, const Quatd& q, double sp, double satt);

    const NavState& state() const { return x_; }
    const Mat15& cov() const { return P_; }
    Vec3 pos_sigma() const;
    Vec3 vel_sigma() const;
    Vec3 att_sigma() const;
    Vec3 accel_nav() const { return a_nav_; }
    Vec3 omega_body() const { return w_body_; }
    double last_nis() const { return last_nis_; }
    int rejected() const { return rejected_; }
    int accepted() const { return accepted_; }

    static Vec15 error_between(const NavState& est, const NavState& truth);
    double nees(const NavState& truth) const;

private:
    template <int M>
    bool update(const Vec<M>& r, const Mat<M, 15>& H, const Mat<M, M>& R, double gate, int& reject_count);
    void inject(const Vec15& dx);

    NavState x_;
    Mat15 P_ = Mat15::identity();
    EkfConfig cfg_;
    Vec3 a_nav_ = Vec3::zero(), w_body_ = Vec3::zero();
    double last_nis_ = 0.0;
    int rejected_ = 0, accepted_ = 0;
    int gps_rej_ = 0, baro_rej_ = 0, lidar_rej_ = 0;
};

}  // namespace gnc
