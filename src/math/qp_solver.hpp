#pragma once
// Primal-dual ADMM solver for convex quadratic programs
//     minimize 0.5 x^T P x + q^T x   subject to   l <= A x <= u
// (OSQP splitting). A is stored CSR; the reduced KKT matrix P + sigma I + A^T diag(rho) A
// is factored with a skyline (envelope) Cholesky, which exploits the banded node-to-node
// structure of discretized trajectory problems (plus a dense arrow row for free final time).
#include <cstddef>
#include <limits>
#include <vector>

namespace gnc::qp {

inline constexpr double kInf = std::numeric_limits<double>::infinity();

struct Triplet {
    int r, c;
    double v;
};

struct CsrMatrix {
    int rows = 0, cols = 0;
    std::vector<int> row_ptr, col;
    std::vector<double> val;

    static CsrMatrix from_triplets(int rows, int cols, std::vector<Triplet> t);
    void multiply(const double* x, double* y) const;             // y = A x
    void multiply_transpose(const double* x, double* y) const;   // y = A^T x
};

struct Problem {
    int n = 0;
    std::vector<Triplet> P_upper;  // upper-triangular (r <= c) entries of symmetric P
    std::vector<double> q;
    CsrMatrix A;
    std::vector<double> l, u;
};

struct Settings {
    double rho = 0.1;
    double sigma = 1e-6;
    double alpha = 1.6;
    double eps_abs = 1e-6;
    double eps_rel = 1e-6;
    int max_iter = 4000;
    int check_every = 10;
    int scaling_iters = 10;
    bool adaptive_rho = true;
    bool polish = true;
    int polish_iters = 12;
};

enum class Status { Solved, SolvedInaccurate, MaxIterations, NumericalError };

struct Result {
    std::vector<double> x, y, z;
    Status status = Status::NumericalError;
    int iterations = 0;
    double prim_res = kInf;   // ||Ax - z||_inf, unscaled
    double dual_res = kInf;   // ||Px + q + A^T y||_inf, unscaled
    double objective = kInf;
    bool polished = false;
};

Result solve(const Problem& prob, const Settings& s = {}, const std::vector<double>* x0 = nullptr,
             const std::vector<double>* y0 = nullptr);

// KKT residuals of an arbitrary primal/dual pair (projected z = clip(Ax, l, u)).
void kkt_residuals(const Problem& prob, const std::vector<double>& x, const std::vector<double>& y,
                   double& prim, double& dual, double& complementarity);

// Skyline Cholesky for SPD matrices with a known lower envelope.
class SkylineCholesky {
public:
    void init_structure(int n, const std::vector<int>& first_col);
    void clear();
    void add(int i, int j, double v);  // accumulates into lower triangle (i >= j)
    bool factor();
    void solve(double* b) const;       // in-place L L^T x = b
    int n() const { return n_; }
    std::size_t nnz() const { return data_.size(); }

private:
    int n_ = 0;
    std::vector<int> first_;
    std::vector<std::size_t> start_;
    std::vector<double> data_;
};

}  // namespace gnc::qp
