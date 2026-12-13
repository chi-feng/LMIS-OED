#include "lmis/student_t.hpp"

#include <cmath>

namespace lmis {

double t_log_density(double nu, std::span<const double> mean, std::span<const double> whiten,
                     double log_norm, std::span<const double> x) {
  const std::size_t p = mean.size();
  const double* w = whiten.data();
  double dist2 = 0.0;
  for (std::size_t a = 0; a < p; ++a) {
    double z = 0.0;
    for (std::size_t b = 0; b <= a; ++b) z += *w++ * (x[b] - mean[b]);
    dist2 += z * z;
  }
  return log_norm - 0.5 * (nu + static_cast<double>(p)) * std::log1p(dist2 / nu);
}

StudentT::StudentT(double nu_, Vector mean_, const Matrix& scale, bool allow_jitter)
    : nu(nu_), mean(std::move(mean_)), chol(cholesky_spd(scale, allow_jitter)) {
  const std::size_t p = mean.size();
  const Matrix inverse = chol.triangularView<Eigen::Lower>().solve(Matrix::Identity(p, p));
  whiten.reserve(p * (p + 1) / 2);
  for (std::size_t a = 0; a < p; ++a)
    for (std::size_t b = 0; b <= a; ++b) whiten.push_back(inverse(a, b));
  log_norm = t_logconst(nu, p) - chol.diagonal().array().log().sum();
}

void StudentT::sample(RandomSource& rng, MatrixRef out) const {
  const std::size_t n = out.rows(), p = mean.size();
  Vector chi2(n);
  rng.chi_square(nu, {chi2.data(), n});
  Matrix z(n, p);
  rng.normal(flat(z));
  out.noalias() = z * chol.transpose();
  out.array().colwise() *= (nu / chi2.array()).sqrt();
  out.rowwise() += mean.transpose();
}

TDensityKernel::TDensityKernel(double nu, std::size_t dim)
    : inv_nu_(1.0 / nu), exponent_(0.5 * (nu + static_cast<double>(dim))) {
  // When 4 * exponent is an integer (nu = 2.5, or any multiple of 1/2, in any dimension) the
  // power is built from multiplications and square roots, several times faster than std::pow.
  const double quarters = 4.0 * exponent_;
  if (std::abs(quarters - std::round(quarters)) < 1e-12 && quarters <= 200.0) {
    const int q = static_cast<int>(std::lround(quarters));
    whole_ = q / 4;
    quarters_ = q % 4;
  }
}

void TDensityKernel::neg_power(double* t) const {
  if (whole_ < 0) {
    for (std::size_t j = 0; j < block; ++j) t[j] = std::pow(t[j], -exponent_);
    return;
  }
  double power[block];
  for (std::size_t j = 0; j < block; ++j) power[j] = 1.0;
  for (int s = 0; s < whole_; ++s)
    for (std::size_t j = 0; j < block; ++j) power[j] *= t[j];
  if (quarters_ != 0) {
    double root[block];
    for (std::size_t j = 0; j < block; ++j) root[j] = std::sqrt(t[j]);
    if (quarters_ == 2) {
      for (std::size_t j = 0; j < block; ++j) power[j] *= root[j];
    } else {  // t^(1/4), or t^(3/4) = t^(1/2) t^(1/4)
      for (std::size_t j = 0; j < block; ++j)
        power[j] *= quarters_ == 3 ? root[j] * std::sqrt(root[j]) : std::sqrt(root[j]);
    }
  }
  for (std::size_t j = 0; j < block; ++j) t[j] = 1.0 / power[j];
}

void TDensityKernel::add(std::span<const double> mean, std::span<const double> whiten, double norm,
                         const double* points, std::size_t stride, std::size_t count,
                         double* dens) const {
  const std::size_t p = mean.size();
  for (std::size_t j0 = 0; j0 < count; j0 += block) {
    double dist2[block] = {};  // |W (x - mean)|^2, accumulated row by row of W
    const double* w = whiten.data();
    for (std::size_t a = 0; a < p; ++a) {
      double z[block] = {};
      for (std::size_t b = 0; b <= a; ++b) {
        const double wab = *w++, mean_b = mean[b];
        const double* x = points + b * stride + j0;
        for (std::size_t j = 0; j < block; ++j) z[j] += wab * (x[j] - mean_b);
      }
      for (std::size_t j = 0; j < block; ++j) dist2[j] += z[j] * z[j];
    }
    double t[block];
    for (std::size_t j = 0; j < block; ++j) t[j] = 1.0 + dist2[j] * inv_nu_;
    neg_power(t);
    for (std::size_t j = 0; j < block; ++j) dens[j0 + j] += norm * t[j];
  }
}

}  // namespace lmis
