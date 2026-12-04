#pragma once
// Forward-mode automatic differentiation: Dual<T, N> carries a value and an N-wide gradient.
// One evaluation of f(x + e_i) on seeded duals yields the full Jacobian column set exactly
// (no truncation error), which is how the ES-EKF transition matrix and the SCvx
// linearizations are formed.
#include <array>
#include <cmath>

namespace gnc {

template <typename T, int N>
struct Dual {
    T v{};
    std::array<T, N> d{};

    constexpr Dual() = default;
    constexpr Dual(double x) : v(T(x)) { d.fill(T(0)); }  // NOLINT: implicit lift of constants
    constexpr Dual(T x, const std::array<T, N>& g) : v(x), d(g) {}

    static constexpr Dual variable(T x, int idx) {
        Dual r(x);
        r.d[static_cast<std::size_t>(idx)] = T(1);
        return r;
    }

    constexpr Dual& operator+=(const Dual& o) { v += o.v; for (int i = 0; i < N; ++i) d[i] += o.d[i]; return *this; }
    constexpr Dual& operator-=(const Dual& o) { v -= o.v; for (int i = 0; i < N; ++i) d[i] -= o.d[i]; return *this; }
    constexpr Dual& operator*=(const Dual& o) {
        for (int i = 0; i < N; ++i) d[i] = d[i] * o.v + v * o.d[i];
        v *= o.v;
        return *this;
    }
    constexpr Dual& operator/=(const Dual& o) {
        const T inv = T(1) / o.v;
        const T q = v * inv;
        for (int i = 0; i < N; ++i) d[i] = (d[i] - q * o.d[i]) * inv;
        v = q;
        return *this;
    }
};

template <typename T, int N> constexpr Dual<T, N> operator+(Dual<T, N> a, const Dual<T, N>& b) { return a += b; }
template <typename T, int N> constexpr Dual<T, N> operator-(Dual<T, N> a, const Dual<T, N>& b) { return a -= b; }
template <typename T, int N> constexpr Dual<T, N> operator*(Dual<T, N> a, const Dual<T, N>& b) { return a *= b; }
template <typename T, int N> constexpr Dual<T, N> operator/(Dual<T, N> a, const Dual<T, N>& b) { return a /= b; }
template <typename T, int N> constexpr Dual<T, N> operator-(Dual<T, N> a) {
    a.v = -a.v;
    for (auto& g : a.d) g = -g;
    return a;
}

template <typename T, int N> constexpr Dual<T, N> operator+(Dual<T, N> a, double b) { a.v += b; return a; }
template <typename T, int N> constexpr Dual<T, N> operator+(double b, Dual<T, N> a) { a.v += b; return a; }
template <typename T, int N> constexpr Dual<T, N> operator-(Dual<T, N> a, double b) { a.v -= b; return a; }
template <typename T, int N> constexpr Dual<T, N> operator-(double b, const Dual<T, N>& a) { return Dual<T, N>(b) - a; }
template <typename T, int N> constexpr Dual<T, N> operator*(Dual<T, N> a, double b) {
    a.v *= b;
    for (auto& g : a.d) g *= b;
    return a;
}
template <typename T, int N> constexpr Dual<T, N> operator*(double b, Dual<T, N> a) { return a * b; }
template <typename T, int N> constexpr Dual<T, N> operator/(Dual<T, N> a, double b) { return a * (1.0 / b); }
template <typename T, int N> constexpr Dual<T, N> operator/(double b, const Dual<T, N>& a) { return Dual<T, N>(b) / a; }

template <typename T, int N> constexpr bool operator<(const Dual<T, N>& a, const Dual<T, N>& b) { return a.v < b.v; }
template <typename T, int N> constexpr bool operator>(const Dual<T, N>& a, const Dual<T, N>& b) { return a.v > b.v; }
template <typename T, int N> constexpr bool operator<(const Dual<T, N>& a, double b) { return a.v < b; }
template <typename T, int N> constexpr bool operator>(const Dual<T, N>& a, double b) { return a.v > b; }

namespace detail {
template <typename T, int N>
constexpr Dual<T, N> chain(const Dual<T, N>& a, T fv, T dfdv) {
    Dual<T, N> r;
    r.v = fv;
    for (int i = 0; i < N; ++i) r.d[i] = dfdv * a.d[i];
    return r;
}
}  // namespace detail

template <typename T, int N> inline Dual<T, N> sin(const Dual<T, N>& a) { using std::sin, std::cos; return detail::chain(a, sin(a.v), cos(a.v)); }
template <typename T, int N> inline Dual<T, N> cos(const Dual<T, N>& a) { using std::sin, std::cos; return detail::chain(a, cos(a.v), -sin(a.v)); }
template <typename T, int N> inline Dual<T, N> exp(const Dual<T, N>& a) { using std::exp; const T e = exp(a.v); return detail::chain(a, e, e); }
template <typename T, int N> inline Dual<T, N> log(const Dual<T, N>& a) { using std::log; return detail::chain(a, log(a.v), T(1) / a.v); }
template <typename T, int N> inline Dual<T, N> sqrt(const Dual<T, N>& a) {
    using std::sqrt;
    const T s = sqrt(a.v);
    return detail::chain(a, s, s > T(0) ? T(0.5) / s : T(0));
}
template <typename T, int N> inline Dual<T, N> pow(const Dual<T, N>& a, double p) {
    using std::pow;
    const T f = pow(a.v, p);
    return detail::chain(a, f, p * pow(a.v, p - 1.0));
}
template <typename T, int N> inline Dual<T, N> tanh(const Dual<T, N>& a) {
    using std::tanh;
    const T t = tanh(a.v);
    return detail::chain(a, t, T(1) - t * t);
}
template <typename T, int N> inline Dual<T, N> atan2(const Dual<T, N>& y, const Dual<T, N>& x) {
    using std::atan2;
    Dual<T, N> r;
    r.v = atan2(y.v, x.v);
    const T den = x.v * x.v + y.v * y.v;
    for (int i = 0; i < N; ++i) r.d[i] = (x.v * y.d[i] - y.v * x.d[i]) / den;
    return r;
}
template <typename T, int N> inline Dual<T, N> fabs(const Dual<T, N>& a) { return a.v < T(0) ? -a : a; }

template <typename T> constexpr T value_of(const T& x) { return x; }
template <typename T, int N> constexpr T value_of(const Dual<T, N>& x) { return x.v; }

}  // namespace gnc
