#include "gnc/es_ekf.hpp"

#include <cmath>

#include "math/autodiff.hpp"
#include "math/geodesy.hpp"

namespace gnc {

namespace {
using D15 = Dual<double, 15>;

const earth::Site& site() { static const earth::Site s = earth::starbase_site(); return s; }

template <typename T>
struct NavT {
    Vec<3, T> p, v;
    Quat<T> q;
    Vec<3, T> ba, bg;
};

template <typename T>
Vec<3, T> lift(const Vec3& v) { Vec<3, T> o; for (int i = 0; i < 3; ++i) o[i] = T(v[i]); return o; }

// One strapdown step: attitude by the exponential map, velocity/position by trapezoid on
// the mid-interval attitude, with Earth-rate removal, Coriolis, centrifugal and J2 gravity.
template <typename T>
NavT<T> mechanize(const NavT<T>& x, const ImuSample& imu, Vec3* a_out = nullptr) {
    const double dt = imu.dt;
    const Vec<3, T> we = lift<T>(site().omega_ned());
    const Vec<3, T> pole = lift<T>(site().spin_axis_ned());
    const Vec<3, T> c = lift<T>(site().center_ned());
    NavT<T> n = x;
    const Mat<3, 3, T> R0 = dcm(x.q);
    const Vec<3, T> w_ib = lift<T>(imu.w) - x.bg;
    const Vec<3, T> w_nb = w_ib - transpose(R0) * we;
    n.q = normalize(x.q * quat_exp(w_nb * T(dt)));
    const Quat<T> qm = normalize(x.q * quat_exp(w_nb * T(0.5 * dt)));
    const Vec<3, T> f_n = dcm(qm) * (lift<T>(imu.f) - x.ba);
    const Vec<3, T> rc = x.p - c;
    const Vec<3, T> a = f_n + earth::gravity_j2(rc, pole) - cross(we, x.v) * T(2.0) - cross(we, cross(we, rc));
    n.v = x.v + a * T(dt);
    n.p = x.p + x.v * T(dt) + a * T(0.5 * dt * dt);
    if (a_out) for (int i = 0; i < 3; ++i) (*a_out)[i] = value_of(a[i]);
    return n;
}
}  // namespace

void EsEkf::init(const NavState& x0, const Mat15& P0, const EkfConfig& cfg) {
    x_ = x0;
    P_ = P0;
    cfg_ = cfg;
    rejected_ = accepted_ = 0;
    gps_rej_ = baro_rej_ = lidar_rej_ = 0;
}

void EsEkf::propagate(const ImuSample& imu) {
    if (imu.dt <= 0.0) return;
    NavT<D15> xd;
    for (int i = 0; i < 3; ++i) {
        xd.p[i] = D15::variable(x_.p[i], i);
        xd.v[i] = D15::variable(x_.v[i], 3 + i);
        xd.ba[i] = D15::variable(x_.ba[i], 9 + i);
        xd.bg[i] = D15::variable(x_.bg[i], 12 + i);
    }
    Vec<3, D15> dth;
    for (int i = 0; i < 3; ++i) dth[i] = D15::variable(0.0, 6 + i);
    const Quat<D15> qh{D15(x_.q.w), D15(x_.q.x), D15(x_.q.y), D15(x_.q.z)};
    xd.q = qh * quat_exp(dth);

    const NavT<D15> nd = mechanize(xd, imu, &a_nav_);
    NavState xn;
    for (int i = 0; i < 3; ++i) {
        xn.p[i] = nd.p[i].v;
        xn.v[i] = nd.v[i].v;
        xn.ba[i] = nd.ba[i].v;
        xn.bg[i] = nd.bg[i].v;
    }
    xn.q = normalize(Quatd{nd.q.w.v, nd.q.x.v, nd.q.y.v, nd.q.z.v});
    const Quat<D15> qn_inv{D15(xn.q.w), D15(-xn.q.x), D15(-xn.q.y), D15(-xn.q.z)};
    const Vec<3, D15> eth = quat_log(qn_inv * nd.q);

    Mat15 Phi;
    for (int j = 0; j < 15; ++j)
        for (int i = 0; i < 3; ++i) {
            Phi(i, j) = nd.p[i].d[static_cast<std::size_t>(j)];
            Phi(3 + i, j) = nd.v[i].d[static_cast<std::size_t>(j)];
            Phi(6 + i, j) = eth[i].d[static_cast<std::size_t>(j)];
            Phi(9 + i, j) = nd.ba[i].d[static_cast<std::size_t>(j)];
            Phi(12 + i, j) = nd.bg[i].d[static_cast<std::size_t>(j)];
        }

    const double dt = imu.dt;
    const double qa = cfg_.sigma_a * cfg_.sigma_a, qg = cfg_.sigma_g * cfg_.sigma_g;
    // Exploit exact sparsity of Phi (rows 6..8 only depend on cols 6..8 & 12..14; rows 9..14 are identity)
    // and symmetry of P_ = Phi * P_ * Phi^T + Q to avoid dense 15x15 zero multiplications.
    Mat15 T = Mat15::zero();
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 15; ++j) {
            double s = 0.0;
            for (int k = 0; k < 15; ++k) s += Phi(i, k) * P_(k, j);
            T(i, j) = s;
        }
    }
    for (int i = 6; i < 9; ++i) {
        for (int j = 0; j < 15; ++j) {
            T(i, j) = Phi(i, 6) * P_(6, j) + Phi(i, 7) * P_(7, j) + Phi(i, 8) * P_(8, j) +
                      Phi(i, 12) * P_(12, j) + Phi(i, 13) * P_(13, j) + Phi(i, 14) * P_(14, j);
        }
    }
    for (int i = 9; i < 15; ++i) {
        for (int j = 0; j < 15; ++j) T(i, j) = P_(i, j);
    }

    Mat15 Pn = Mat15::zero();
    for (int i = 0; i < 15; ++i) {
        for (int j = i; j < 6; ++j) {
            double s = 0.0;
            for (int k = 0; k < 15; ++k) s += T(i, k) * Phi(j, k);
            Pn(i, j) = Pn(j, i) = s;
        }
        for (int j = std::max(i, 6); j < 9; ++j) {
            const double s = T(i, 6) * Phi(j, 6) + T(i, 7) * Phi(j, 7) + T(i, 8) * Phi(j, 8) +
                             T(i, 12) * Phi(j, 12) + T(i, 13) * Phi(j, 13) + T(i, 14) * Phi(j, 14);
            Pn(i, j) = Pn(j, i) = s;
        }
        for (int j = std::max(i, 9); j < 15; ++j) {
            Pn(i, j) = Pn(j, i) = T(i, j);
        }
    }
    for (int i = 0; i < 3; ++i) {
        Pn(i, i) += qa * dt * dt * dt / 3.0;
        const double qpv = qa * dt * dt / 2.0;
        Pn(i, 3 + i) += qpv;
        Pn(3 + i, i) += qpv;
        Pn(3 + i, 3 + i) += qa * dt;
        Pn(6 + i, 6 + i) += qg * dt;
        Pn(9 + i, 9 + i) += cfg_.sigma_ba * cfg_.sigma_ba * dt;
        Pn(12 + i, 12 + i) += cfg_.sigma_bg * cfg_.sigma_bg * dt;
    }
    P_ = Pn;
    x_ = xn;
    w_body_ = imu.w - x_.bg;
}

template <int M>
bool EsEkf::update(const Vec<M>& r, const Mat<M, 15>& H, const Mat<M, M>& R, double gate, int& reject_count) {
    const Mat<15, M> PHt = P_ * transpose(H);
    const Mat<M, M> S = H * PHt + R;
    bool ok = false;
    const Mat<M, M> Sinv = inverse(S, &ok);
    if (!ok) return false;
    const double nis = dot(r, Sinv * r);
    last_nis_ = nis;
    if (nis > gate && reject_count < cfg_.max_consecutive_rejects) {
        ++reject_count;
        ++rejected_;
        return false;
    }
    reject_count = 0;
    ++accepted_;
    const Mat<15, M> K = PHt * Sinv;
    const Mat15 IKH = Mat15::identity() - K * H;
    P_ = symmetrize(IKH * P_ * transpose(IKH) + K * R * transpose(K));
    inject(K * r);
    return true;
}

void EsEkf::inject(const Vec15& dx) {
    for (int i = 0; i < 3; ++i) {
        x_.p[i] += dx[i];
        x_.v[i] += dx[3 + i];
        x_.ba[i] += dx[9 + i];
        x_.bg[i] += dx[12 + i];
    }
    x_.q = normalize(x_.q * quat_exp(vec3(dx[6], dx[7], dx[8])));
}

bool EsEkf::update_gps(const Vec3& p, const Vec3& v, double sxy, double sz, double sv) {
    Vec<6> r;
    Mat<6, 15> H = Mat<6, 15>::zero();
    Mat<6, 6> R = Mat<6, 6>::zero();
    for (int i = 0; i < 3; ++i) {
        r[i] = p[i] - x_.p[i];
        r[3 + i] = v[i] - x_.v[i];
        H(i, i) = 1.0;
        H(3 + i, 3 + i) = 1.0;
        R(3 + i, 3 + i) = sv * sv;
    }
    R(0, 0) = R(1, 1) = sxy * sxy;
    R(2, 2) = sz * sz;
    return update<6>(r, H, R, cfg_.gate_p_6, gps_rej_);
}

bool EsEkf::update_baro(double h, double sigma) {
    const Vec3 rc = x_.p - site().center_ned();
    const double rn = norm(rc);
    Vec<1> r;
    r[0] = h - (rn - earth::kRadius);
    Mat<1, 15> H = Mat<1, 15>::zero();
    for (int i = 0; i < 3; ++i) H(0, i) = rc[i] / rn;
    Mat<1, 1> R;
    R(0, 0) = sigma * sigma;
    return update<1>(r, H, R, cfg_.gate_p_1, baro_rej_);
}

bool EsEkf::update_lidar(const Vec3& p, const Quatd& q, double sp, double satt) {
    Vec<6> r;
    Mat<6, 15> H = Mat<6, 15>::zero();
    Mat<6, 6> R = Mat<6, 6>::zero();
    const Vec3 eq = attitude_error(x_.q, q);
    for (int i = 0; i < 3; ++i) {
        r[i] = p[i] - x_.p[i];
        r[3 + i] = eq[i];
        H(i, i) = 1.0;
        H(3 + i, 6 + i) = 1.0;
        R(i, i) = sp * sp;
        R(3 + i, 3 + i) = satt * satt;
    }
    return update<6>(r, H, R, cfg_.gate_p_6, lidar_rej_);
}

Vec3 EsEkf::pos_sigma() const { return vec3(std::sqrt(P_(0, 0)), std::sqrt(P_(1, 1)), std::sqrt(P_(2, 2))); }
Vec3 EsEkf::vel_sigma() const { return vec3(std::sqrt(P_(3, 3)), std::sqrt(P_(4, 4)), std::sqrt(P_(5, 5))); }
Vec3 EsEkf::att_sigma() const { return vec3(std::sqrt(P_(6, 6)), std::sqrt(P_(7, 7)), std::sqrt(P_(8, 8))); }

Vec15 EsEkf::error_between(const NavState& est, const NavState& tr) {
    Vec15 e;
    const Vec3 eq = attitude_error(est.q, tr.q);
    for (int i = 0; i < 3; ++i) {
        e[i] = tr.p[i] - est.p[i];
        e[3 + i] = tr.v[i] - est.v[i];
        e[6 + i] = eq[i];
        e[9 + i] = tr.ba[i] - est.ba[i];
        e[12 + i] = tr.bg[i] - est.bg[i];
    }
    return e;
}

double EsEkf::nees(const NavState& truth) const {
    const Vec15 e = error_between(x_, truth);
    Mat15 L;
    if (!cholesky(P_, L)) return 1e9;
    const Vec15 s = cholesky_solve(L, e);
    return dot(e, s);
}

}  // namespace gnc
