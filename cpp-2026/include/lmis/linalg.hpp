// Small numerical helpers shared by the estimators. Everything here is deterministic and free of
// side effects.
#pragma once

#include <Eigen/Dense>

#include <cassert>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>

namespace lmis {

/// Samples are stored one per row, so a row is a contiguous parameter vector.
using Matrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using Vector = Eigen::VectorXd;
using MatrixRef = Eigen::Ref<Matrix>;
using ConstMatrixRef = Eigen::Ref<const Matrix>;

inline constexpr double log_2pi = 1.8378770664093454835606594728112;
inline constexpr double neg_inf = -std::numeric_limits<double>::infinity();

/// Thrown when a biasing distribution would have no density. This is the support condition of the
/// paper made explicit: a multivariate t whose scale matrix is not positive definite does not
/// dominate the integrand, so the inner importance sampling estimators are not defined.
/// Also thrown when an inner estimate comes out zero or not a number, because no inner sample
/// had positive likelihood: its logarithm, and with it the estimate of the EIG, does not exist.
struct SupportError : std::runtime_error {
  using std::runtime_error::runtime_error;
};

/// Row i of a matrix as a span (rows are contiguous because Matrix is row-major).
inline std::span<const double> row(const Matrix& m, std::size_t i) {
  const std::size_t n = m.cols();
  return {m.data() + i * n, n};
}
inline std::span<double> row(Matrix& m, std::size_t i) {
  const std::size_t n = m.cols();
  return {m.data() + i * n, n};
}
/// All entries of a matrix (or of a block of whole rows), row by row.
inline std::span<double> flat(MatrixRef m) {
  assert(m.rows() <= 1 || m.outerStride() == m.cols());  // contiguous
  return {m.data(), static_cast<std::size_t>(m.size())};
}

/// log(sum(exp(a))) without overflow; -inf if every entry is -inf (or a is empty).
double logsumexp(std::span<const double> a);

/// log(exp(a) + exp(b)) without overflow.
double logaddexp(double a, double b);

/// Effective sample size (sum w)^2 / sum w^2 of unnormalised log weights; 0 if all weights vanish.
double ess_from_logw(std::span<const double> logw);

/// Lower Cholesky factor of a symmetric matrix (its lower triangle is read).
/// A matrix that is not numerically positive definite raises SupportError, unless `allow_jitter`:
/// then the smallest sufficient multiple of the identity is added first (starting at 1e-12 of the
/// mean diagonal, times ten until it works). That is a numerical floor, not a nugget: the
/// resulting distribution can be absurdly narrow.
Matrix cholesky_spd(const Matrix& c, bool allow_jitter = false);

/// Normalising constant of the p-variate t_nu density, without the determinant term:
/// log Gamma((nu+p)/2) - log Gamma(nu/2) - (p/2) log(nu pi).
double t_logconst(double nu, std::size_t p);

/// Weighted first and second moments of points stored coordinate-wise: coordinate a of point j
/// is x[a * stride + j], j < w.size(). Both add to their last argument, so that the moments of
/// several point sets can be accumulated.
///   add_weighted_sum:      sum += sum_j w_j x_j
///   add_weighted_scatter:  upper triangle of scatter += sum_j w_j (x_j - centre)(x_j - centre)'
void add_weighted_sum(const double* x, std::size_t stride, std::span<const double> w, Vector& sum);
void add_weighted_scatter(const double* x, std::size_t stride, std::span<const double> w,
                          const Vector& centre, Matrix& scatter);

/// The conditional of N(mean, cov) given that its leading entries equal theta:
///   mean = mean_e + C_te' C_tt^{-1} (theta - mean_t),   cov = C_ee - C_te' C_tt^{-1} C_te,
/// and dist2 = (theta - mean_t)' C_tt^{-1} (theta - mean_t). cov must be positive definite.
struct GaussianConditional {
  Vector mean;
  Matrix cov;
  double dist2;
};
GaussianConditional condition_gaussian(const Vector& mean, const Matrix& cov, std::span<const double> theta);

}  // namespace lmis
