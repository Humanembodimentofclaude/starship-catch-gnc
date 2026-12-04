#pragma once
// Fixed-size dense linear algebra. Storage is row-major; Vec<N> is an N x 1 column.
// The scalar type is templated so the same kernels run on double and on Dual<double, N>.
#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>

namespace gnc {

template <int R, int C, typename T = double>
struct Mat {
    static_assert(R > 0 && C > 0);
    std::array<T, static_cast<std::size_t>(R * C)> a{};

    static constexpr int rows = R;
    static constexpr int cols = C;

    constexpr T& operator()(int i, int j) { return a[static_cast<std::size_t>(i * C + j)]; }
    constexpr const T& operator()(int i, int j) const { return a[static_cast<std::size_t>(i * C + j)]; }
    constexpr T& operator[](int i) { return a[static_cast<std::size_t>(i)]; }
    constexpr const T& operator[](int i) const { return a[static_cast<std::size_t>(i)]; }

    static constexpr Mat zero() { Mat m; for (auto& x : m.a) x = T(0.0); return m; }
    static constexpr Mat identity() {
        static_assert(R == C);
        Mat m = zero();
        for (int i = 0; i < R; ++i) m(i, i) = T(1.0);
        return m;
    }
    static constexpr Mat diag(const std::array<double, static_cast<std::size_t>(R)>& d) {
        static_assert(R == C);
        Mat m = zero();
        for (int i = 0; i < R; ++i) m(i, i) = T(d[static_cast<std::size_t>(i)]);
        return m;
    }

    constexpr Mat& operator+=(const Mat& o) { for (std::size_t i = 0; i < a.size(); ++i) a[i] += o.a[i]; return *this; }
    constexpr Mat& operator-=(const Mat& o) { for (std::size_t i = 0; i < a.size(); ++i) a[i] -= o.a[i]; return *this; }
    constexpr Mat& operator*=(const T& s) { for (auto& x : a) x *= s; return *this; }

    template <int R2, int C2>
    constexpr Mat<R2, C2, T> block(int r0, int c0) const {
        Mat<R2, C2, T> b;
        for (int i = 0; i < R2; ++i)
            for (int j = 0; j < C2; ++j) b(i, j) = (*this)(r0 + i, c0 + j);
        return b;
    }
    template <int R2, int C2>
    constexpr void set_block(int r0, int c0, const Mat<R2, C2, T>& b) {
        for (int i = 0; i < R2; ++i)
            for (int j = 0; j < C2; ++j) (*this)(r0 + i, c0 + j) = b(i, j);
    }
};

template <int N, typename T = double>
using Vec = Mat<N, 1, T>;
using Vec3 = Vec<3>;
using Mat3 = Mat<3, 3>;

template <typename T = double>
constexpr Vec<3, T> vec3(T x, T y, T z) { Vec<3, T> v; v[0] = x; v[1] = y; v[2] = z; return v; }

template <int R, int C, typename T>
constexpr Mat<R, C, T> operator+(Mat<R, C, T> l, const Mat<R, C, T>& r) { return l += r; }
template <int R, int C, typename T>
constexpr Mat<R, C, T> operator-(Mat<R, C, T> l, const Mat<R, C, T>& r) { return l -= r; }
template <int R, int C, typename T>
constexpr Mat<R, C, T> operator-(Mat<R, C, T> m) { for (auto& x : m.a) x = -x; return m; }
template <int R, int C, typename T>
constexpr Mat<R, C, T> operator*(Mat<R, C, T> m, const T& s) { return m *= s; }
template <int R, int C, typename T>
constexpr Mat<R, C, T> operator*(const T& s, Mat<R, C, T> m) { return m *= s; }
template <int R, int C, typename T>
constexpr Mat<R, C, T> operator/(Mat<R, C, T> m, const T& s) { const T inv = T(1.0) / s; return m *= inv; }

// Mixed scalar overloads so that Mat<..., Dual> * double compiles without explicit casts.
template <int R, int C, typename T>
    requires(!std::is_same_v<T, double>)
constexpr Mat<R, C, T> operator*(Mat<R, C, T> m, double s) { for (auto& x : m.a) x = x * s; return m; }
template <int R, int C, typename T>
    requires(!std::is_same_v<T, double>)
constexpr Mat<R, C, T> operator*(double s, Mat<R, C, T> m) { for (auto& x : m.a) x = x * s; return m; }

template <int R, int K, int C, typename T>
constexpr Mat<R, C, T> operator*(const Mat<R, K, T>& l, const Mat<K, C, T>& r) {
    Mat<R, C, T> out = Mat<R, C, T>::zero();
    for (int i = 0; i < R; ++i)
        for (int k = 0; k < K; ++k) {
            const T lik = l(i, k);
            for (int j = 0; j < C; ++j) out(i, j) += lik * r(k, j);
        }
    return out;
}

template <int R, int C, typename T>
constexpr Mat<C, R, T> transpose(const Mat<R, C, T>& m) {
    Mat<C, R, T> t;
    for (int i = 0; i < R; ++i)
        for (int j = 0; j < C; ++j) t(j, i) = m(i, j);
    return t;
}

template <int N, typename T>
constexpr T dot(const Vec<N, T>& a, const Vec<N, T>& b) {
    T s = T(0.0);
    for (int i = 0; i < N; ++i) s += a[i] * b[i];
    return s;
}

template <typename T>
constexpr Vec<3, T> cross(const Vec<3, T>& a, const Vec<3, T>& b) {
    Vec<3, T> c;
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
    return c;
}

template <typename T>
constexpr Mat<3, 3, T> skew(const Vec<3, T>& v) {
    Mat<3, 3, T> s = Mat<3, 3, T>::zero();
    s(0, 1) = -v[2]; s(0, 2) = v[1];
    s(1, 0) = v[2];  s(1, 2) = -v[0];
    s(2, 0) = -v[1]; s(2, 1) = v[0];
    return s;
}

template <int N, typename T>
inline T norm(const Vec<N, T>& v) { using std::sqrt; return sqrt(dot(v, v)); }

template <int N, typename T>
inline Vec<N, T> normalized(const Vec<N, T>& v) {
    const T n = norm(v);
    return v * (T(1.0) / n);
}

template <int R, int C>
inline double max_abs(const Mat<R, C>& m) {
    double s = 0.0;
    for (double x : m.a) s = std::fmax(s, std::fabs(x));
    return s;
}

template <int N>
constexpr Mat<N, N> symmetrize(const Mat<N, N>& m) {
    Mat<N, N> s;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) s(i, j) = 0.5 * (m(i, j) + m(j, i));
    return s;
}

// Lower-triangular Cholesky factor, A = L L^T. Returns false if A is not positive definite.
template <int N>
constexpr bool cholesky(const Mat<N, N>& A, Mat<N, N>& L) {
    L = Mat<N, N>::zero();
    for (int j = 0; j < N; ++j) {
        double d = A(j, j);
        for (int k = 0; k < j; ++k) d -= L(j, k) * L(j, k);
        if (!(d > 0.0)) return false;
        const double ljj = std::sqrt(d);
        L(j, j) = ljj;
        for (int i = j + 1; i < N; ++i) {
            double s = A(i, j);
            for (int k = 0; k < j; ++k) s -= L(i, k) * L(j, k);
            L(i, j) = s / ljj;
        }
    }
    return true;
}

template <int N, int M>
constexpr Mat<N, M> cholesky_solve(const Mat<N, N>& L, const Mat<N, M>& B) {
    Mat<N, M> X = B;
    for (int c = 0; c < M; ++c) {
        for (int i = 0; i < N; ++i) {
            double s = X(i, c);
            for (int k = 0; k < i; ++k) s -= L(i, k) * X(k, c);
            X(i, c) = s / L(i, i);
        }
        for (int i = N - 1; i >= 0; --i) {
            double s = X(i, c);
            for (int k = i + 1; k < N; ++k) s -= L(k, i) * X(k, c);
            X(i, c) = s / L(i, i);
        }
    }
    return X;
}

// Doolittle LU with partial pivoting; returns false on (numerically) singular input.
template <int N>
constexpr bool lu_decompose(Mat<N, N>& A, std::array<int, static_cast<std::size_t>(N)>& piv) {
    for (int i = 0; i < N; ++i) piv[static_cast<std::size_t>(i)] = i;
    for (int k = 0; k < N; ++k) {
        int p = k;
        double best = std::fabs(A(k, k));
        for (int i = k + 1; i < N; ++i)
            if (std::fabs(A(i, k)) > best) { best = std::fabs(A(i, k)); p = i; }
        if (best < 1e-300) return false;
        if (p != k) {
            for (int j = 0; j < N; ++j) { const double t = A(k, j); A(k, j) = A(p, j); A(p, j) = t; }
            const int t = piv[static_cast<std::size_t>(k)];
            piv[static_cast<std::size_t>(k)] = piv[static_cast<std::size_t>(p)];
            piv[static_cast<std::size_t>(p)] = t;
        }
        for (int i = k + 1; i < N; ++i) {
            A(i, k) /= A(k, k);
            const double f = A(i, k);
            for (int j = k + 1; j < N; ++j) A(i, j) -= f * A(k, j);
        }
    }
    return true;
}

template <int N, int M>
constexpr Mat<N, M> lu_solve(const Mat<N, N>& LU, const std::array<int, static_cast<std::size_t>(N)>& piv,
                             const Mat<N, M>& B) {
    Mat<N, M> X;
    for (int i = 0; i < N; ++i)
        for (int c = 0; c < M; ++c) X(i, c) = B(piv[static_cast<std::size_t>(i)], c);
    for (int c = 0; c < M; ++c) {
        for (int i = 0; i < N; ++i)
            for (int k = 0; k < i; ++k) X(i, c) -= LU(i, k) * X(k, c);
        for (int i = N - 1; i >= 0; --i) {
            for (int k = i + 1; k < N; ++k) X(i, c) -= LU(i, k) * X(k, c);
            X(i, c) /= LU(i, i);
        }
    }
    return X;
}

// Gauss-Jordan inverse with partial pivoting. ok=false flags a singular matrix.
template <int N>
constexpr Mat<N, N> inverse(const Mat<N, N>& Ain, bool* ok = nullptr) {
    Mat<N, N> A = Ain;
    Mat<N, N> I = Mat<N, N>::identity();
    for (int c = 0; c < N; ++c) {
        int p = c;
        double best = std::fabs(A(c, c));
        for (int r = c + 1; r < N; ++r)
            if (std::fabs(A(r, c)) > best) { best = std::fabs(A(r, c)); p = r; }
        if (best < 1e-300) { if (ok) *ok = false; return Mat<N, N>::zero(); }
        if (p != c)
            for (int j = 0; j < N; ++j) {
                double t = A(c, j); A(c, j) = A(p, j); A(p, j) = t;
                t = I(c, j); I(c, j) = I(p, j); I(p, j) = t;
            }
        const double inv = 1.0 / A(c, c);
        for (int j = 0; j < N; ++j) { A(c, j) *= inv; I(c, j) *= inv; }
        for (int r = 0; r < N; ++r) {
            if (r == c) continue;
            const double f = A(r, c);
            if (f == 0.0) continue;
            for (int j = 0; j < N; ++j) { A(r, j) -= f * A(c, j); I(r, j) -= f * I(c, j); }
        }
    }
    if (ok) *ok = true;
    return I;
}

// Structure-preserving doubling algorithm for the DARE
//   P = A^T P A - A^T P B (R + B^T P B)^{-1} B^T P A + Q.
// Iterates A_{k+1} = A_k W^{-1} A_k, G_{k+1} = G_k + A_k W^{-1} G_k A_k^T,
// H_{k+1} = H_k + A_k^T H_k W^{-1} A_k with W = I + G_k H_k; H_k -> P quadratically.
template <int N, int M>
inline Mat<N, N> solve_dare(const Mat<N, N>& A, const Mat<N, M>& B, const Mat<N, N>& Q, const Mat<M, M>& R,
                            int* iterations = nullptr, double tol = 1e-12) {
    Mat<N, N> Ak = A;
    Mat<N, N> Gk = B * inverse(R) * transpose(B);
    Mat<N, N> Hk = Q;
    const Mat<N, N> I = Mat<N, N>::identity();
    int it = 0;
    for (; it < 64; ++it) {
        const Mat<N, N> Winv = inverse(I + Gk * Hk);
        const Mat<N, N> AW = Ak * Winv;
        const Mat<N, N> Hn = Hk + transpose(Ak) * Hk * Winv * Ak;
        const Mat<N, N> Gn = Gk + AW * Gk * transpose(Ak);
        Ak = AW * Ak;
        const double dh = max_abs(Hn - Hk);
        const double sc = std::fmax(1.0, max_abs(Hn));
        Hk = symmetrize(Hn);
        Gk = symmetrize(Gn);
        if (dh <= tol * sc) { ++it; break; }
    }
    if (iterations) *iterations = it;
    return Hk;
}

template <int N, int M>
inline Mat<M, N> dlqr_gain(const Mat<N, N>& A, const Mat<N, M>& B, const Mat<N, N>& P, const Mat<M, M>& R) {
    const Mat<M, M> S = R + transpose(B) * P * B;
    return inverse(S) * transpose(B) * P * A;
}

template <int N, int M>
inline double dare_residual(const Mat<N, N>& A, const Mat<N, M>& B, const Mat<N, N>& Q, const Mat<M, M>& R,
                            const Mat<N, N>& P) {
    const Mat<M, M> S = R + transpose(B) * P * B;
    const Mat<N, N> rhs = transpose(A) * P * A - transpose(A) * P * B * inverse(S) * transpose(B) * P * A + Q;
    return max_abs(rhs - P) / std::fmax(1.0, max_abs(P));
}

}  // namespace gnc
