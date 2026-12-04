#include "math/qp_solver.hpp"

#include <algorithm>
#include <cmath>

namespace gnc::qp {

CsrMatrix CsrMatrix::from_triplets(int rows, int cols, std::vector<Triplet> t) {
    std::sort(t.begin(), t.end(), [](const Triplet& a, const Triplet& b) { return a.r != b.r ? a.r < b.r : a.c < b.c; });
    CsrMatrix M;
    M.rows = rows;
    M.cols = cols;
    M.row_ptr.assign(static_cast<std::size_t>(rows) + 1, 0);
    M.col.reserve(t.size());
    M.val.reserve(t.size());
    int last_r = -1, last_c = -1;
    for (const auto& e : t) {
        if (e.r == last_r && e.c == last_c) { M.val.back() += e.v; continue; }
        M.col.push_back(e.c);
        M.val.push_back(e.v);
        M.row_ptr[static_cast<std::size_t>(e.r) + 1]++;
        last_r = e.r;
        last_c = e.c;
    }
    for (int r = 0; r < rows; ++r) M.row_ptr[static_cast<std::size_t>(r) + 1] += M.row_ptr[static_cast<std::size_t>(r)];
    return M;
}

void CsrMatrix::multiply(const double* x, double* y) const {
    for (int r = 0; r < rows; ++r) {
        double s = 0.0;
        for (int k = row_ptr[static_cast<std::size_t>(r)]; k < row_ptr[static_cast<std::size_t>(r) + 1]; ++k)
            s += val[static_cast<std::size_t>(k)] * x[col[static_cast<std::size_t>(k)]];
        y[r] = s;
    }
}

void CsrMatrix::multiply_transpose(const double* x, double* y) const {
    std::fill(y, y + cols, 0.0);
    for (int r = 0; r < rows; ++r) {
        const double xr = x[r];
        if (xr == 0.0) continue;
        for (int k = row_ptr[static_cast<std::size_t>(r)]; k < row_ptr[static_cast<std::size_t>(r) + 1]; ++k)
            y[col[static_cast<std::size_t>(k)]] += val[static_cast<std::size_t>(k)] * xr;
    }
}

void SkylineCholesky::init_structure(int n, const std::vector<int>& first_col) {
    n_ = n;
    first_ = first_col;
    start_.assign(static_cast<std::size_t>(n), 0);
    std::size_t s = 0;
    for (int i = 0; i < n; ++i) {
        start_[static_cast<std::size_t>(i)] = s;
        s += static_cast<std::size_t>(i - first_[static_cast<std::size_t>(i)] + 1);
    }
    data_.assign(s, 0.0);
}

void SkylineCholesky::clear() { std::fill(data_.begin(), data_.end(), 0.0); }

void SkylineCholesky::add(int i, int j, double v) {
    if (i < j) std::swap(i, j);
    const auto ui = static_cast<std::size_t>(i);
    data_[start_[ui] + static_cast<std::size_t>(j - first_[ui])] += v;
}

bool SkylineCholesky::factor() {
    for (int i = 0; i < n_; ++i) {
        const auto ui = static_cast<std::size_t>(i);
        const int fi = first_[ui];
        double* Li = data_.data() + start_[ui];  // Li[k - fi] = L(i, k)
        for (int j = fi; j <= i; ++j) {
            const auto uj = static_cast<std::size_t>(j);
            const int fj = first_[uj];
            const double* Lj = data_.data() + start_[uj];
            double s = Li[j - fi];
            const int k0 = std::max(fi, fj);
            for (int k = k0; k < j; ++k) s -= Li[k - fi] * Lj[k - fj];
            if (j < i) {
                Li[j - fi] = s / Lj[j - fj];
            } else {
                if (!(s > 0.0) || !std::isfinite(s)) return false;
                Li[i - fi] = std::sqrt(s);
            }
        }
    }
    return true;
}

void SkylineCholesky::solve(double* b) const {
    for (int i = 0; i < n_; ++i) {
        const auto ui = static_cast<std::size_t>(i);
        const int fi = first_[ui];
        const double* Li = data_.data() + start_[ui];
        double s = b[i];
        for (int k = fi; k < i; ++k) s -= Li[k - fi] * b[k];
        b[i] = s / Li[i - fi];
    }
    for (int i = n_ - 1; i >= 0; --i) {
        const auto ui = static_cast<std::size_t>(i);
        const int fi = first_[ui];
        const double* Li = data_.data() + start_[ui];
        b[i] /= Li[i - fi];
        const double xi = b[i];
        for (int k = fi; k < i; ++k) b[k] -= Li[k - fi] * xi;
    }
}

namespace {

double inf_norm(const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) s = std::fmax(s, std::fabs(x));
    return s;
}

struct Scaled {
    int n = 0, m = 0;
    CsrMatrix P;  // full symmetric, CSR
    CsrMatrix A;
    std::vector<double> q, l, u, D, E;
    double c = 1.0;
};

CsrMatrix full_symmetric(int n, const std::vector<Triplet>& up) {
    std::vector<Triplet> t;
    t.reserve(up.size() * 2);
    for (const auto& e : up) {
        int r = e.r, c = e.c;
        if (r > c) std::swap(r, c);
        t.push_back({r, c, e.v});
        if (r != c) t.push_back({c, r, e.v});
    }
    return CsrMatrix::from_triplets(n, n, std::move(t));
}

void ruiz_scale(Scaled& S, int iters) {
    const int n = S.n, m = S.m;
    S.D.assign(static_cast<std::size_t>(n), 1.0);
    S.E.assign(static_cast<std::size_t>(m), 1.0);
    std::vector<double> d(static_cast<std::size_t>(n)), e(static_cast<std::size_t>(m));
    auto clampn = [](double x) { return std::clamp(x, 1e-4, 1e4); };
    for (int it = 0; it < iters; ++it) {
        std::fill(d.begin(), d.end(), 0.0);
        std::fill(e.begin(), e.end(), 0.0);
        for (int r = 0; r < n; ++r)
            for (int k = S.P.row_ptr[static_cast<std::size_t>(r)]; k < S.P.row_ptr[static_cast<std::size_t>(r) + 1]; ++k)
                d[static_cast<std::size_t>(r)] = std::fmax(d[static_cast<std::size_t>(r)], std::fabs(S.P.val[static_cast<std::size_t>(k)]));
        for (int r = 0; r < m; ++r)
            for (int k = S.A.row_ptr[static_cast<std::size_t>(r)]; k < S.A.row_ptr[static_cast<std::size_t>(r) + 1]; ++k) {
                const double a = std::fabs(S.A.val[static_cast<std::size_t>(k)]);
                const auto c = static_cast<std::size_t>(S.A.col[static_cast<std::size_t>(k)]);
                d[c] = std::fmax(d[c], a);
                e[static_cast<std::size_t>(r)] = std::fmax(e[static_cast<std::size_t>(r)], a);
            }
        for (auto& x : d) x = 1.0 / std::sqrt(clampn(x == 0.0 ? 1.0 : x));
        for (auto& x : e) x = 1.0 / std::sqrt(clampn(x == 0.0 ? 1.0 : x));
        for (int r = 0; r < n; ++r)
            for (int k = S.P.row_ptr[static_cast<std::size_t>(r)]; k < S.P.row_ptr[static_cast<std::size_t>(r) + 1]; ++k)
                S.P.val[static_cast<std::size_t>(k)] *= d[static_cast<std::size_t>(r)] * d[static_cast<std::size_t>(S.P.col[static_cast<std::size_t>(k)])];
        for (int r = 0; r < m; ++r)
            for (int k = S.A.row_ptr[static_cast<std::size_t>(r)]; k < S.A.row_ptr[static_cast<std::size_t>(r) + 1]; ++k)
                S.A.val[static_cast<std::size_t>(k)] *= e[static_cast<std::size_t>(r)] * d[static_cast<std::size_t>(S.A.col[static_cast<std::size_t>(k)])];
        for (int j = 0; j < n; ++j) { S.q[static_cast<std::size_t>(j)] *= d[static_cast<std::size_t>(j)]; S.D[static_cast<std::size_t>(j)] *= d[static_cast<std::size_t>(j)]; }
        for (int i = 0; i < m; ++i) S.E[static_cast<std::size_t>(i)] *= e[static_cast<std::size_t>(i)];
    }
    // Cost scaling keeps the objective O(1) relative to constraint residuals.
    double pcol = 0.0;
    if (n > 0) {
        std::vector<double> cn(static_cast<std::size_t>(n), 0.0);
        for (int r = 0; r < n; ++r)
            for (int k = S.P.row_ptr[static_cast<std::size_t>(r)]; k < S.P.row_ptr[static_cast<std::size_t>(r) + 1]; ++k)
                cn[static_cast<std::size_t>(r)] = std::fmax(cn[static_cast<std::size_t>(r)], std::fabs(S.P.val[static_cast<std::size_t>(k)]));
        for (double x : cn) pcol += x;
        pcol /= n;
    }
    const double qn = inf_norm(S.q);
    double c = std::fmax(pcol, qn);
    c = (c < 1e-4) ? 1.0 : 1.0 / std::clamp(c, 1e-4, 1e4);
    S.c = c;
    for (auto& v : S.P.val) v *= c;
    for (auto& v : S.q) v *= c;
    for (int i = 0; i < m; ++i) {
        const double ei = S.E[static_cast<std::size_t>(i)];
        if (std::isfinite(S.l[static_cast<std::size_t>(i)])) S.l[static_cast<std::size_t>(i)] *= ei;
        if (std::isfinite(S.u[static_cast<std::size_t>(i)])) S.u[static_cast<std::size_t>(i)] *= ei;
    }
}

std::vector<int> envelope(const Scaled& S) {
    std::vector<int> first(static_cast<std::size_t>(S.n));
    for (int i = 0; i < S.n; ++i) first[static_cast<std::size_t>(i)] = i;
    for (int r = 0; r < S.n; ++r)
        for (int k = S.P.row_ptr[static_cast<std::size_t>(r)]; k < S.P.row_ptr[static_cast<std::size_t>(r) + 1]; ++k) {
            const int c = S.P.col[static_cast<std::size_t>(k)];
            if (c < r) first[static_cast<std::size_t>(r)] = std::min(first[static_cast<std::size_t>(r)], c);
        }
    for (int r = 0; r < S.m; ++r) {
        const int k0 = S.A.row_ptr[static_cast<std::size_t>(r)], k1 = S.A.row_ptr[static_cast<std::size_t>(r) + 1];
        if (k0 == k1) continue;
        const int cmin = S.A.col[static_cast<std::size_t>(k0)];  // columns are sorted within a row
        for (int k = k0; k < k1; ++k) {
            const auto c = static_cast<std::size_t>(S.A.col[static_cast<std::size_t>(k)]);
            first[c] = std::min(first[c], cmin);
        }
    }
    return first;
}

bool build_and_factor(SkylineCholesky& K, const Scaled& S, double sigma, const std::vector<double>& rho,
                      const std::vector<char>* active) {
    K.clear();
    for (int r = 0; r < S.n; ++r) {
        for (int k = S.P.row_ptr[static_cast<std::size_t>(r)]; k < S.P.row_ptr[static_cast<std::size_t>(r) + 1]; ++k) {
            const int c = S.P.col[static_cast<std::size_t>(k)];
            if (c <= r) K.add(r, c, S.P.val[static_cast<std::size_t>(k)]);
        }
        K.add(r, r, sigma);
    }
    for (int r = 0; r < S.m; ++r) {
        if (active && !(*active)[static_cast<std::size_t>(r)]) continue;
        const double w = rho[static_cast<std::size_t>(r)];
        const int k0 = S.A.row_ptr[static_cast<std::size_t>(r)], k1 = S.A.row_ptr[static_cast<std::size_t>(r) + 1];
        for (int a = k0; a < k1; ++a) {
            const double va = w * S.A.val[static_cast<std::size_t>(a)];
            const int ca = S.A.col[static_cast<std::size_t>(a)];
            for (int b = k0; b <= a; ++b) K.add(ca, S.A.col[static_cast<std::size_t>(b)], va * S.A.val[static_cast<std::size_t>(b)]);
        }
    }
    return K.factor();
}

struct Residuals {
    double prim, dual, prim_scale, dual_scale;
};

// Unscaled residuals evaluated from scaled iterates.
Residuals residuals(const Scaled& S, const std::vector<double>& x, const std::vector<double>& z,
                    const std::vector<double>& y, std::vector<double>& Ax, std::vector<double>& Px,
                    std::vector<double>& Aty) {
    S.A.multiply(x.data(), Ax.data());
    S.P.multiply(x.data(), Px.data());
    S.A.multiply_transpose(y.data(), Aty.data());
    Residuals R{0, 0, 0, 0};
    double nAx = 0, nz = 0;
    for (int i = 0; i < S.m; ++i) {
        const double ei = 1.0 / S.E[static_cast<std::size_t>(i)];
        R.prim = std::fmax(R.prim, std::fabs(ei * (Ax[static_cast<std::size_t>(i)] - z[static_cast<std::size_t>(i)])));
        nAx = std::fmax(nAx, std::fabs(ei * Ax[static_cast<std::size_t>(i)]));
        nz = std::fmax(nz, std::fabs(ei * z[static_cast<std::size_t>(i)]));
    }
    double nPx = 0, nAty = 0, nq = 0;
    for (int j = 0; j < S.n; ++j) {
        const double dj = 1.0 / (S.D[static_cast<std::size_t>(j)] * S.c);
        const auto uj = static_cast<std::size_t>(j);
        R.dual = std::fmax(R.dual, std::fabs(dj * (Px[uj] + S.q[uj] + Aty[uj])));
        nPx = std::fmax(nPx, std::fabs(dj * Px[uj]));
        nAty = std::fmax(nAty, std::fabs(dj * Aty[uj]));
        nq = std::fmax(nq, std::fabs(dj * S.q[uj]));
    }
    R.prim_scale = std::fmax(nAx, nz);
    R.dual_scale = std::fmax(nPx, std::fmax(nAty, nq));
    return R;
}

}  // namespace

void kkt_residuals(const Problem& prob, const std::vector<double>& x, const std::vector<double>& y, double& prim,
                   double& dual, double& comp) {
    const int n = prob.n, m = prob.A.rows;
    const CsrMatrix P = full_symmetric(n, prob.P_upper);
    std::vector<double> Ax(static_cast<std::size_t>(m)), Px(static_cast<std::size_t>(n)), Aty(static_cast<std::size_t>(n));
    prob.A.multiply(x.data(), Ax.data());
    P.multiply(x.data(), Px.data());
    prob.A.multiply_transpose(y.data(), Aty.data());
    prim = 0.0;
    comp = 0.0;
    for (int i = 0; i < m; ++i) {
        const auto ui = static_cast<std::size_t>(i);
        const double v = Ax[ui];
        const double viol = std::fmax(0.0, std::fmax(prob.l[ui] - v, v - prob.u[ui]));
        prim = std::fmax(prim, viol);
        // y_i < 0 only allowed on an active lower bound, y_i > 0 only on an active upper bound.
        const double yi = y[ui];
        double c = 0.0;
        if (yi > 0.0) c = std::isfinite(prob.u[ui]) ? yi * std::fabs(prob.u[ui] - v) : yi;
        if (yi < 0.0) c = std::isfinite(prob.l[ui]) ? -yi * std::fabs(v - prob.l[ui]) : -yi;
        comp = std::fmax(comp, c);
    }
    dual = 0.0;
    for (int j = 0; j < n; ++j) {
        const auto uj = static_cast<std::size_t>(j);
        dual = std::fmax(dual, std::fabs(Px[uj] + prob.q[uj] + Aty[uj]));
    }
}

Result solve(const Problem& prob, const Settings& s, const std::vector<double>* x0, const std::vector<double>* y0) {
    Scaled S;
    S.n = prob.n;
    S.m = prob.A.rows;
    S.P = full_symmetric(prob.n, prob.P_upper);
    S.A = prob.A;
    S.q = prob.q;
    S.l = prob.l;
    S.u = prob.u;
    ruiz_scale(S, s.scaling_iters);
    const int n = S.n, m = S.m;
    const auto un = static_cast<std::size_t>(n), um = static_cast<std::size_t>(m);

    std::vector<double> rho(um);
    double rho_bar = s.rho;
    auto set_rho = [&](double rb) {
        for (int i = 0; i < m; ++i) {
            const auto ui = static_cast<std::size_t>(i);
            const bool lo_inf = !std::isfinite(S.l[ui]), hi_inf = !std::isfinite(S.u[ui]);
            if (lo_inf && hi_inf) rho[ui] = 1e-6;
            else if (std::fabs(S.u[ui] - S.l[ui]) < 1e-12) rho[ui] = 1e3 * rb;
            else rho[ui] = rb;
        }
    };
    set_rho(rho_bar);

    SkylineCholesky K;
    K.init_structure(n, envelope(S));
    Result res;
    if (!build_and_factor(K, S, s.sigma, rho, nullptr)) { res.status = Status::NumericalError; return res; }

    std::vector<double> x(un, 0.0), z(um, 0.0), y(um, 0.0), xt(un), zt(um), rhs(un), tmp(um);
    std::vector<double> Ax(um), Px(un), Aty(un);
    if (x0 && x0->size() == un)
        for (int j = 0; j < n; ++j) x[static_cast<std::size_t>(j)] = (*x0)[static_cast<std::size_t>(j)] / S.D[static_cast<std::size_t>(j)];
    if (y0 && y0->size() == um)
        for (int i = 0; i < m; ++i) y[static_cast<std::size_t>(i)] = (*y0)[static_cast<std::size_t>(i)] * S.c / S.E[static_cast<std::size_t>(i)];
    S.A.multiply(x.data(), z.data());
    for (int i = 0; i < m; ++i) z[static_cast<std::size_t>(i)] = std::clamp(z[static_cast<std::size_t>(i)], S.l[static_cast<std::size_t>(i)], S.u[static_cast<std::size_t>(i)]);

    Residuals R{kInf, kInf, 1, 1};
    bool converged = false;
    int it = 0;
    for (it = 1; it <= s.max_iter; ++it) {
        for (int i = 0; i < m; ++i) tmp[static_cast<std::size_t>(i)] = rho[static_cast<std::size_t>(i)] * z[static_cast<std::size_t>(i)] - y[static_cast<std::size_t>(i)];
        S.A.multiply_transpose(tmp.data(), rhs.data());
        for (int j = 0; j < n; ++j) rhs[static_cast<std::size_t>(j)] += s.sigma * x[static_cast<std::size_t>(j)] - S.q[static_cast<std::size_t>(j)];
        K.solve(rhs.data());
        xt = rhs;
        S.A.multiply(xt.data(), zt.data());
        for (int j = 0; j < n; ++j) x[static_cast<std::size_t>(j)] = s.alpha * xt[static_cast<std::size_t>(j)] + (1.0 - s.alpha) * x[static_cast<std::size_t>(j)];
        for (int i = 0; i < m; ++i) {
            const auto ui = static_cast<std::size_t>(i);
            const double zh = s.alpha * zt[ui] + (1.0 - s.alpha) * z[ui];
            const double zn = std::clamp(zh + y[ui] / rho[ui], S.l[ui], S.u[ui]);
            y[ui] += rho[ui] * (zh - zn);
            z[ui] = zn;
        }
        if (it % s.check_every != 0 && it != s.max_iter) continue;
        R = residuals(S, x, z, y, Ax, Px, Aty);
        const double ep = s.eps_abs + s.eps_rel * R.prim_scale;
        const double ed = s.eps_abs + s.eps_rel * R.dual_scale;
        if (R.prim <= ep && R.dual <= ed) { converged = true; break; }
        if (s.adaptive_rho && it % (5 * s.check_every) == 0) {
            const double pn = R.prim / std::fmax(R.prim_scale, 1e-30);
            const double dn = R.dual / std::fmax(R.dual_scale, 1e-30);
            const double ratio = std::sqrt(pn / std::fmax(dn, 1e-30));
            const double nr = std::clamp(rho_bar * ratio, 1e-6, 1e6);
            if (nr > 5.0 * rho_bar || nr < 0.2 * rho_bar) {
                rho_bar = nr;
                set_rho(rho_bar);
                if (!build_and_factor(K, S, s.sigma, rho, nullptr)) { res.status = Status::NumericalError; return res; }
            }
        }
    }
    res.iterations = std::min(it, s.max_iter);
    res.status = converged ? Status::Solved : Status::MaxIterations;
    res.prim_res = R.prim;
    res.dual_res = R.dual;

    // Active-set polishing via the method of multipliers on the identified active constraints.
    std::vector<double> xs = x, ys = y, zs = z;
    if (s.polish && std::isfinite(R.prim)) {
        std::vector<char> act(um, 0);
        std::vector<double> b(um, 0.0);
        for (int i = 0; i < m; ++i) {
            const auto ui = static_cast<std::size_t>(i);
            if (std::fabs(S.u[ui] - S.l[ui]) < 1e-12) { act[ui] = 1; b[ui] = S.l[ui]; }
            else if (z[ui] - S.l[ui] < -y[ui]) { act[ui] = 1; b[ui] = S.l[ui]; }
            else if (S.u[ui] - z[ui] < y[ui]) { act[ui] = 1; b[ui] = S.u[ui]; }
        }
        const double rp = 1e5, dl = 1e-9;
        std::vector<double> rp_vec(um, rp);
        SkylineCholesky Kp;
        Kp.init_structure(n, envelope(S));
        if (build_and_factor(Kp, S, dl, rp_vec, &act)) {
            std::vector<double> xp = x, yp(um, 0.0), r2(un), t2(um), Axp(um);
            for (int i = 0; i < m; ++i) if (act[static_cast<std::size_t>(i)]) yp[static_cast<std::size_t>(i)] = y[static_cast<std::size_t>(i)];
            for (int k = 0; k < s.polish_iters; ++k) {
                for (int i = 0; i < m; ++i) {
                    const auto ui = static_cast<std::size_t>(i);
                    t2[ui] = act[ui] ? (rp * b[ui] - yp[ui]) : 0.0;
                }
                S.A.multiply_transpose(t2.data(), r2.data());
                for (int j = 0; j < n; ++j) r2[static_cast<std::size_t>(j)] += dl * xp[static_cast<std::size_t>(j)] - S.q[static_cast<std::size_t>(j)];
                Kp.solve(r2.data());
                xp = r2;
                S.A.multiply(xp.data(), Axp.data());
                for (int i = 0; i < m; ++i) {
                    const auto ui = static_cast<std::size_t>(i);
                    if (act[ui]) yp[ui] += rp * (Axp[ui] - b[ui]);
                }
            }
            S.A.multiply(xp.data(), Axp.data());
            std::vector<double> zp(um);
            bool signs_ok = true;
            for (int i = 0; i < m; ++i) {
                const auto ui = static_cast<std::size_t>(i);
                zp[ui] = std::clamp(Axp[ui], S.l[ui], S.u[ui]);
                if (act[ui] && std::fabs(S.u[ui] - S.l[ui]) >= 1e-12) {
                    const bool lower = (b[ui] == S.l[ui]);
                    if (lower && yp[ui] > 1e-9) signs_ok = false;
                    if (!lower && yp[ui] < -1e-9) signs_ok = false;
                }
            }
            const Residuals Rp = residuals(S, xp, zp, yp, Ax, Px, Aty);
            if (signs_ok && std::isfinite(Rp.prim) && std::isfinite(Rp.dual) &&
                Rp.prim <= std::fmax(R.prim, 1e-10) && Rp.dual <= std::fmax(R.dual, 1e-10)) {
                xs = xp; ys = yp; zs = zp;
                res.prim_res = Rp.prim;
                res.dual_res = Rp.dual;
                res.polished = true;
                if (!converged) {
                    const double ep = s.eps_abs + s.eps_rel * Rp.prim_scale;
                    const double ed = s.eps_abs + s.eps_rel * Rp.dual_scale;
                    if (Rp.prim <= ep && Rp.dual <= ed) res.status = Status::Solved;
                }
            }
        }
    }

    res.x.resize(un);
    res.y.resize(um);
    res.z.resize(um);
    for (int j = 0; j < n; ++j) res.x[static_cast<std::size_t>(j)] = S.D[static_cast<std::size_t>(j)] * xs[static_cast<std::size_t>(j)];
    for (int i = 0; i < m; ++i) {
        const auto ui = static_cast<std::size_t>(i);
        res.y[ui] = S.E[ui] * ys[ui] / S.c;
        res.z[ui] = zs[ui] / S.E[ui];
    }
    const CsrMatrix Pf = full_symmetric(prob.n, prob.P_upper);
    std::vector<double> px(un);
    Pf.multiply(res.x.data(), px.data());
    double obj = 0.0;
    for (int j = 0; j < n; ++j) obj += 0.5 * res.x[static_cast<std::size_t>(j)] * px[static_cast<std::size_t>(j)] + prob.q[static_cast<std::size_t>(j)] * res.x[static_cast<std::size_t>(j)];
    res.objective = obj;
    return res;
}

}  // namespace gnc::qp
