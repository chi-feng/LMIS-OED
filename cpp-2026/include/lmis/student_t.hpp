// The multivariate t distribution in two forms: one distribution to sample from and evaluate
// exactly (StudentT), and a batch kernel that adds the densities of many of them at many points
// (TDensityKernel), which is the inner loop of layered multiple importance sampling.
#pragma once

#include "lmis/linalg.hpp"
#include "lmis/random.hpp"

#include <span>
#include <vector>

namespace lmis {

/// log density of t_nu(mean, L L') at x, given W = L^{-1} as the rows of its lower triangle
/// (`whiten`, p (p + 1) / 2 numbers) and the log density at the mean (`log_norm`).
double t_log_density(double nu, std::span<const double> mean, std::span<const double> whiten,
                     double log_norm, std::span<const double> x);

/// t_nu(mean, scale): the biasing distributions q_marg and q_cond of the paper.
struct StudentT {
  double nu;
  Vector mean;
  Matrix chol;                 ///< lower factor L of the scale matrix, scale = L L'
  std::vector<double> whiten;  ///< L^{-1}, lower triangle row by row: |L^{-1}(x - mean)|^2 is the Mahalanobis distance
  double log_norm;             ///< log density at the mean

  /// Throws SupportError if `scale` is not positive definite (see cholesky_spd for `allow_jitter`).
  StudentT(double nu, Vector mean, const Matrix& scale, bool allow_jitter = false);

  double log_density(std::span<const double> x) const {
    return t_log_density(nu, {mean.data(), static_cast<std::size_t>(mean.size())}, whiten, log_norm, x);
  }

  /// One draw per row of `out`: mean + sqrt(nu / chi2) L z. Consumes out.rows() chi-square draws,
  /// then out.size() normal draws (row by row).
  void sample(RandomSource& rng, MatrixRef out) const;
};

/// Adds the density of one t distribution at many points to an accumulator, eight points at a
/// time so that the compiler keeps the arithmetic in SIMD registers. Points are stored
/// coordinate-wise (coordinate a of point j at points[a * stride + j]); `count` must be a
/// multiple of `block` (pad with any finite points).
class TDensityKernel {
 public:
  static constexpr std::size_t block = 8;

  TDensityKernel(double nu, std::size_t dim);

  /// dens[j] += norm * (1 + |W (x_j - mean)|^2 / nu)^(-(nu + dim) / 2)   for j < count,
  /// with W given as in t_log_density and norm = exp(log_norm).
  void add(std::span<const double> mean, std::span<const double> whiten, double norm,
           const double* points, std::size_t stride, std::size_t count, double* dens) const;

 private:
  void neg_power(double* t) const;  // t[0..block) -> t^(-exponent_), t >= 1

  double inv_nu_, exponent_;
  int whole_ = -1, quarters_ = 0;  // exponent_ = whole_ + quarters_ / 4 when that is exact
};

}  // namespace lmis
