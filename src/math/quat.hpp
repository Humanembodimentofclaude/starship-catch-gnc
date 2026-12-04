#pragma once
// Hamilton unit quaternions q = [w, x, y, z], q (x) p composition, active rotation
// v_N = q (x) v_B (x) q*  =>  q encodes body-to-navigation attitude, R_NB(q) v_B = v_N.
#include <cmath>
#include "math/autodiff.hpp"
#include "math/linalg.hpp"

namespace gnc {

template <typename T = double>
struct Quat {
    T w{1.0}, x{0.0}, y{0.0}, z{0.0};

    static constexpr Quat identity() { return Quat{T(1.0), T(0.0), T(0.0), T(0.0)}; }
    constexpr Vec<3, T> vec() const { return vec3<T>(x, y, z); }
};
using Quatd = Quat<double>;

template <typename T>
constexpr Quat<T> operator*(const Quat<T>& a, const Quat<T>& b) {
    return Quat<T>{a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
                   a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
                   a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
                   a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w};
}

template <typename T>
constexpr Quat<T> conj(const Quat<T>& q) { return Quat<T>{q.w, -q.x, -q.y, -q.z}; }

template <typename T>
inline Quat<T> normalize(const Quat<T>& q) {
    using std::sqrt;
    const T n = sqrt(q.w * q.w + q.x * q.x + q.y * q.y + q.z * q.z);
    const T inv = T(1.0) / n;
    return Quat<T>{q.w * inv, q.x * inv, q.y * inv, q.z * inv};
}

// R_NB: columns are body axes resolved in the navigation frame.
template <typename T>
constexpr Mat<3, 3, T> dcm(const Quat<T>& q) {
    Mat<3, 3, T> R;
    const T ww = q.w * q.w, xx = q.x * q.x, yy = q.y * q.y, zz = q.z * q.z;
    const T xy = q.x * q.y, xz = q.x * q.z, yz = q.y * q.z, wx = q.w * q.x, wy = q.w * q.y, wz = q.w * q.z;
    R(0, 0) = ww + xx - yy - zz; R(0, 1) = T(2.0) * (xy - wz);    R(0, 2) = T(2.0) * (xz + wy);
    R(1, 0) = T(2.0) * (xy + wz); R(1, 1) = ww - xx + yy - zz;    R(1, 2) = T(2.0) * (yz - wx);
    R(2, 0) = T(2.0) * (xz - wy); R(2, 1) = T(2.0) * (yz + wx);   R(2, 2) = ww - xx - yy + zz;
    return R;
}

template <typename T>
constexpr Vec<3, T> rotate(const Quat<T>& q, const Vec<3, T>& v) { return dcm(q) * v; }
template <typename T>
constexpr Vec<3, T> rotate_inv(const Quat<T>& q, const Vec<3, T>& v) { return transpose(dcm(q)) * v; }

// SO(3) exponential map: rotation vector (rad) -> unit quaternion. Taylor branch below 1e-8 rad.
template <typename T>
inline Quat<T> quat_exp(const Vec<3, T>& rv) {
    using std::sqrt, std::sin, std::cos;
    const T th2 = dot(rv, rv);
    if (value_of(th2) < 1e-16) {
        const T h = T(0.5);
        return normalize(Quat<T>{T(1.0) - th2 * T(0.125), rv[0] * h, rv[1] * h, rv[2] * h});
    }
    const T th = sqrt(th2);
    const T s = sin(th * T(0.5)) / th;
    return Quat<T>{cos(th * T(0.5)), rv[0] * s, rv[1] * s, rv[2] * s};
}

// SO(3) logarithm on the shortest arc (w >= 0 hemisphere).
template <typename T>
inline Vec<3, T> quat_log(const Quat<T>& qin) {
    using std::sqrt, std::atan2;
    Quat<T> q = qin;
    if (value_of(q.w) < 0.0) q = Quat<T>{-q.w, -q.x, -q.y, -q.z};
    const T vn2 = q.x * q.x + q.y * q.y + q.z * q.z;
    if (value_of(vn2) < 1e-20) return vec3<T>(T(2.0) * q.x, T(2.0) * q.y, T(2.0) * q.z);
    const T vn = sqrt(vn2);
    const T k = T(2.0) * atan2(vn, q.w) / vn;
    return vec3<T>(q.x * k, q.y * k, q.z * k);
}

inline Quatd quat_from_axis_angle(const Vec3& axis, double angle) { return quat_exp(normalized(axis) * angle); }

// Shepperd's method: pick the largest of (trace, R00, R11, R22) to keep the divisor well-conditioned.
inline Quatd quat_from_dcm(const Mat3& R) {
    const double tr = R(0, 0) + R(1, 1) + R(2, 2);
    const double c[4] = {tr, R(0, 0), R(1, 1), R(2, 2)};
    int k = 0;
    for (int i = 1; i < 4; ++i) if (c[i] > c[k]) k = i;
    Quatd q;
    if (k == 0) {
        const double s = 2.0 * std::sqrt(1.0 + tr);
        q = {0.25 * s, (R(2, 1) - R(1, 2)) / s, (R(0, 2) - R(2, 0)) / s, (R(1, 0) - R(0, 1)) / s};
    } else if (k == 1) {
        const double s = 2.0 * std::sqrt(1.0 + R(0, 0) - R(1, 1) - R(2, 2));
        q = {(R(2, 1) - R(1, 2)) / s, 0.25 * s, (R(0, 1) + R(1, 0)) / s, (R(0, 2) + R(2, 0)) / s};
    } else if (k == 2) {
        const double s = 2.0 * std::sqrt(1.0 - R(0, 0) + R(1, 1) - R(2, 2));
        q = {(R(0, 2) - R(2, 0)) / s, (R(0, 1) + R(1, 0)) / s, 0.25 * s, (R(1, 2) + R(2, 1)) / s};
    } else {
        const double s = 2.0 * std::sqrt(1.0 - R(0, 0) - R(1, 1) + R(2, 2));
        q = {(R(1, 0) - R(0, 1)) / s, (R(0, 2) + R(2, 0)) / s, (R(1, 2) + R(2, 1)) / s, 0.25 * s};
    }
    if (q.w < 0.0) q = {-q.w, -q.x, -q.y, -q.z};
    return normalize(q);
}

// Attitude from body x/z axes expressed in nav frame (z re-orthogonalized against x).
inline Quatd quat_from_xz(const Vec3& xb, const Vec3& zb_hint) {
    const Vec3 x = normalized(xb);
    Vec3 z = zb_hint - x * dot(zb_hint, x);
    z = normalized(z);
    const Vec3 y = cross(z, x);
    Mat3 R;
    for (int i = 0; i < 3; ++i) { R(i, 0) = x[i]; R(i, 1) = y[i]; R(i, 2) = z[i]; }
    return quat_from_dcm(R);
}

// Small-angle attitude error, body frame: q_true = q_est (x) exp(dtheta).
inline Vec3 attitude_error(const Quatd& q_est, const Quatd& q_true) { return quat_log(conj(q_est) * q_true); }

inline double quat_angle(const Quatd& a, const Quatd& b) { return norm(attitude_error(a, b)); }

}  // namespace gnc
