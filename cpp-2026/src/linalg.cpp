#include "lmis/linalg.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace lmis {

double logsumexp(std::span<const double> a) {
  double m = neg_inf;
  for (const double v : a) m = std::max(m, v);
  if (!std::isfinite(m)) return m;  // all -inf (or an infinite/NaN entry, which is passed on)
  double s = 0.0;
  for (const double v : a) s += std::exp(v - m);
  return std::log(s) + m;
}

double logaddexp(double a, double b) {
  const double hi = std::max(a, b), lo = std::min(a, b);
  return hi == neg_inf ? neg_inf : hi + std::log1p(std::exp(lo - hi));
}

double ess_from_logw(std::span<const double> logw) {
  double m = neg_inf;
  for (const double v : logw) m = std::max(m, v);
  if (!std::isfinite(m)) return 0.0;
  double s1 = 0.0, s2 = 0.0;
  for (const double v : logw) {
    const double w = std::exp(v - m);
    s1 += w;
    s2 += w * w;
  }
  return s1 * s1 / s2;
}

Matrix cholesky_spd(const Matrix& c, bool allow_jitter) {
  if (!c.allFinite()) throw SupportError("scale matrix has non-finite entries");
  Eigen::LLT<Matrix> llt(c);
  if (llt.info() == Eigen::Success) return llt.matrixL();
  if (!allow_jitter)
    throw SupportError("scale matrix is not positive definite; use a nugget > 0 or singular=jitter");
  const auto p = c.rows();
  double jitter = 1e-12 * std::max(c.trace() / static_cast<double>(p), 1e-12);
  for (int attempt = 0; attempt < 40; ++attempt, jitter *= 10.0) {
    llt.compute(c + jitter * Matrix::Identity(p, p));
    if (llt.info() == Eigen::Success) return llt.matrixL();
  }
  throw SupportError("scale matrix could not be regularised");
}

namespace {

// log Gamma(x) for x > 0 by the Stirling series after shifting the argument above 10 (absolute
// error below 1e-14). std::lgamma is avoided because it writes the global `signgam`, a data race
// when estimates run on several threads.
double log_gamma(double x) {
  double shift = 1.0;
  for (; x < 10.0; x += 1.0) shift *= x;
  const double r = 1.0 / (x * x);
  const double series =
      (1.0 / 12 - r * (1.0 / 360 - r * (1.0 / 1260 - r * (1.0 / 1680 - r * (1.0 / 1188 - r * 691.0 / 360360))))) / x;
  return (x - 0.5) * std::log(x) - x + 0.5 * log_2pi + series - std::log(shift);
}

}  // namespace

double t_logconst(double nu, std::size_t p) {
  const double dim = static_cast<double>(p);
  return log_gamma(0.5 * (nu + dim)) - log_gamma(0.5 * nu) -
         0.5 * dim * std::log(nu * std::numbers::pi);
}

void add_weighted_sum(const double* x, std::size_t stride, std::span<const double> w, Vector& sum) {
  const Eigen::Map<const Eigen::ArrayXd> weight(w.data(), w.size());
  for (Eigen::Index a = 0; a < sum.size(); ++a)
    sum[a] += (weight * Eigen::Map<const Eigen::ArrayXd>(x + a * stride, w.size())).sum();
}

void add_weighted_scatter(const double* x, std::size_t stride, std::span<const double> w,
                          const Vector& centre, Matrix& scatter) {
  const Eigen::Map<const Eigen::ArrayXd> weight(w.data(), w.size());
  const auto coord = [&](Eigen::Index a) {
    return Eigen::Map<const Eigen::ArrayXd>(x + a * stride, w.size()) - centre[a];
  };
  for (Eigen::Index a = 0; a < centre.size(); ++a)
    for (Eigen::Index b = a; b < centre.size(); ++b)
      scatter(a, b) += (weight * coord(a) * coord(b)).sum();
}

GaussianConditional condition_gaussian(const Vector& mean, const Matrix& cov, std::span<const double> theta) {
  const std::size_t nt = theta.size(), ne = mean.size() - nt;
  const Eigen::LLT<Matrix> cov_theta(cov.topLeftCorner(nt, nt));
  const Matrix cross = cov.topRightCorner(nt, ne);
  const Vector resid = Eigen::Map<const Vector>(theta.data(), nt) - mean.head(nt);
  const Vector solved = cov_theta.solve(resid);
  return {mean.tail(ne) + cross.transpose() * solved,
          cov.bottomRightCorner(ne, ne) - cross.transpose() * cov_theta.solve(cross), resid.dot(solved)};
}

}  // namespace lmis
