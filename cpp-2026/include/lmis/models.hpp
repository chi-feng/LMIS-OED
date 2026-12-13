// The model interface, and the two experimental-design models of the paper.
//
// A Model is a value: a forward map G bound to one design d, independent Gaussian priors on the
// working parameters x = (theta, eta) (parameters of interest first), and additive Gaussian
// noise, y = G(x) + eps with eps ~ N(0, noise_sd^2 I). To add a model, write one function that
// returns a Model with your forward map (see `mossbauer` in src/models.cpp, about 25 lines);
// non-Gaussian priors are handled by a change of variables, as the Mossbauer model does with
// its log-normal parameters.
#pragma once

#include "lmis/linalg.hpp"
#include "lmis/random.hpp"

#include <cmath>
#include <functional>
#include <span>
#include <string>
#include <string_view>

namespace lmis {

class Model {
 public:
  /// Evaluates G at every row of x and writes the outputs to the rows of g (x.rows() by n_obs).
  /// Called on whole batches; it must be safe to call from several threads at once.
  using Forward = std::function<void(const ConstMatrixRef& x, MatrixRef g)>;

  Model(std::string name, Vector prior_mean, Vector prior_sd, std::size_t n_theta,
        std::size_t n_obs, double noise_sd, Forward forward);

  // A model does not change once built (the density constants below are derived from these).
  const std::string name;
  const Vector prior_mean, prior_sd;
  const std::size_t n_theta;  ///< number of parameters of interest (the leading entries of x)
  const std::size_t n_obs;
  const double noise_sd;
  const Forward forward;

  std::size_t dim() const { return prior_mean.size(); }
  std::size_t n_eta() const { return dim() - n_theta; }

  /// Fills the rows of x with draws from the prior p(theta, eta).
  void sample_prior(RandomSource& rng, MatrixRef x) const;
  /// Fills the rows of eta with draws from p(eta | theta) (= p(eta): the priors are independent).
  void sample_prior_eta(RandomSource& rng, MatrixRef eta) const;

  /// log p(theta, eta).
  double log_prior(std::span<const double> x) const {
    return log_prior_const_ - 0.5 * scaled_dist2(x, 0);
  }
  /// Normalised log p(eta | theta), which the conditional-likelihood weight needs (eq. 3.6).
  double log_prior_eta(std::span<const double> eta) const {
    return log_prior_eta_const_ - 0.5 * scaled_dist2(eta, n_theta);
  }
  /// log p(y | x, d) from the cached model output g = G(x). Non-finite model output (possible for
  /// heavy-tailed proposals in the Mossbauer model, where exp() overflows) has likelihood zero.
  double log_lik(std::span<const double> y, std::span<const double> g) const {
    double sum = 0.0;
    for (std::size_t o = 0; o < y.size(); ++o) sum += (y[o] - g[o]) * (y[o] - g[o]);
    const double ll = log_lik_const_ - half_inv_var_ * sum;
    return std::isfinite(ll) ? ll : neg_inf;
  }

 private:
  // sum_k ((v_k - mean_{first+k}) / sd_{first+k})^2
  double scaled_dist2(std::span<const double> v, std::size_t first) const {
    double sum = 0.0;
    for (std::size_t k = 0; k < v.size(); ++k) {
      const double z = (v[k] - prior_mean[first + k]) / prior_sd[first + k];
      sum += z * z;
    }
    return sum;
  }

  double log_prior_const_, log_prior_eta_const_, log_lik_const_, half_inv_var_;
};

/// Linear-Gaussian model y = G x + eps, x ~ N(0, I). G uses the diagonal of eq. (4.1),
/// k d followed by k (1 - d). The code fills every off-diagonal entry with 1. The printed
/// matrix shows ones only in the two opposite off-diagonal corners.
class LinearGaussian {
 public:
  LinearGaussian(std::size_t dim, double d, double k = 5.0, double noise_sd = 0.4,
                 std::size_t n_theta = 1);

  Model model() const;
  const Matrix& design_matrix() const { return g_; }
  std::size_t n_theta() const { return n_theta_; }

  double eig_joint() const;    ///< exact EIG in all parameters
  double eig_focused() const;  ///< exact EIG in theta, eta integrated out
  Matrix posterior_cov() const;

  double log_marginal(std::span<const double> y) const;  ///< exact log p(y | d)
  /// log p(y | theta, eta, d), the likelihood at x = (theta, eta).
  double log_likelihood(std::span<const double> y, std::span<const double> x) const;
  /// Exact log p(y | theta, d), nuisance parameters integrated out.
  double log_conditional(std::span<const double> y, std::span<const double> theta) const;

 private:
  Matrix g_;
  double noise_sd_;
  Matrix chol_noise_;  // noise_sd I
  std::size_t n_theta_;
  Matrix chol_marginal_, chol_conditional_;  // of the covariances of y and of y given theta
};

/// Mossbauer spectroscopy example (section 4.2), observed at the velocities `design`:
///   y_j = offset - height * width^2 / (width^2 + (center - d_j)^2) + eps_j,
///   center ~ N(0, 1), log width ~ N(0, 0.3^2), log height ~ N(0, 0.3^2), log offset ~ N(1, 0.2^2).
/// The working parameters are (center, log width, log height, log offset), reordered so that
/// the parameter of interest `poi` ("center", "width", "height" or "offset") comes first.
Model mossbauer(std::span<const double> design, std::string_view poi = "center",
                double noise_sd = 0.1);

}  // namespace lmis
