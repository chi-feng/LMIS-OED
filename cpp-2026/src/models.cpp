#include "lmis/models.hpp"

#include <algorithm>
#include <array>
#include <stdexcept>
#include <vector>

namespace lmis {
namespace {

// x = mean + sd * z, row by row, with z standard normal.
void fill_gaussian(RandomSource& rng, MatrixRef x, const auto& mean, const auto& sd) {
  rng.normal(flat(x));
  x.array().rowwise() *= sd.transpose().array();
  x.rowwise() += mean.transpose();
}

// log N(r; 0, L L') for a lower Cholesky factor L.
double mvn_log_density(const Vector& r, const Matrix& chol) {
  const Vector z = chol.triangularView<Eigen::Lower>().solve(r);
  return -0.5 * static_cast<double>(r.size()) * log_2pi - chol.diagonal().array().log().sum() -
         0.5 * z.squaredNorm();
}

double log_det_spd(const Matrix& a) {
  return 2.0 * Eigen::LLT<Matrix>(a).matrixL().toDenseMatrix().diagonal().array().log().sum();
}

}  // namespace

Model::Model(std::string name_, Vector prior_mean_, Vector prior_sd_, std::size_t n_theta_,
             std::size_t n_obs_, double noise_sd_, Forward forward_)
    : name(std::move(name_)), prior_mean(std::move(prior_mean_)), prior_sd(std::move(prior_sd_)),
      n_theta(n_theta_), n_obs(n_obs_), noise_sd(noise_sd_), forward(std::move(forward_)) {
  if (prior_sd.size() != prior_mean.size() || n_theta < 1 || n_theta > dim() || n_obs < 1 ||
      !(noise_sd > 0.0) || !(prior_sd.array() > 0.0).all() || !forward)
    throw std::invalid_argument("Model: inconsistent sizes or non-positive standard deviations");
  if (!std::isfinite(noise_sd) || !prior_mean.allFinite() || !prior_sd.allFinite())
    throw std::invalid_argument("Model: prior means, prior and noise standard deviations must be finite");
  const double sum_log_sd = prior_sd.array().log().sum();
  const double sum_log_sd_eta = prior_sd.tail(n_eta()).array().log().sum();
  log_prior_const_ = -0.5 * static_cast<double>(dim()) * log_2pi - sum_log_sd;
  log_prior_eta_const_ = -0.5 * static_cast<double>(n_eta()) * log_2pi - sum_log_sd_eta;
  log_lik_const_ = -static_cast<double>(n_obs) * (0.5 * log_2pi + std::log(noise_sd));
  half_inv_var_ = 0.5 / (noise_sd * noise_sd);
}

void Model::sample_prior(RandomSource& rng, MatrixRef x) const {
  fill_gaussian(rng, x, prior_mean, prior_sd);
}

void Model::sample_prior_eta(RandomSource& rng, MatrixRef eta) const {
  fill_gaussian(rng, eta, prior_mean.tail(n_eta()), prior_sd.tail(n_eta()));
}

// ---- linear-Gaussian ---------------------------------------------------------------------------

LinearGaussian::LinearGaussian(std::size_t dim, double d, double k, double noise_sd,
                               std::size_t n_theta)
    : g_(Matrix::Ones(dim, dim)), noise_sd_(noise_sd), n_theta_(n_theta) {
  if (dim < 1 || n_theta < 1 || n_theta > dim)
    throw std::invalid_argument("LinearGaussian: need 1 <= n_theta <= dim");
  if (!std::isfinite(d) || !std::isfinite(k) || !(noise_sd > 0.0) || !std::isfinite(noise_sd))
    throw std::invalid_argument("LinearGaussian: d and k must be finite, noise_sd positive and finite");
  g_.diagonal().setConstant(k * (1.0 - d));
  g_(0, 0) = k * d;
  const Matrix noise = noise_sd * noise_sd * Matrix::Identity(dim, dim);
  const auto g_eta = g_.rightCols(dim - n_theta);
  chol_noise_ = noise_sd * Matrix::Identity(dim, dim);                  // y | theta, eta
  chol_marginal_ = cholesky_spd(g_ * g_.transpose() + noise);           // y ~ N(0, G G' + s^2 I)
  chol_conditional_ = cholesky_spd(g_eta * g_eta.transpose() + noise);  // y | theta
}

Model LinearGaussian::model() const {
  const std::size_t dim = g_.cols();
  return Model("linear-gaussian", Vector::Zero(dim), Vector::Ones(dim), n_theta_, g_.rows(), noise_sd_,
               [g = g_](const ConstMatrixRef& x, MatrixRef out) { out.noalias() = x * g.transpose(); });
}

Matrix LinearGaussian::posterior_cov() const {
  const std::size_t dim = g_.cols();
  const Matrix precision = Matrix::Identity(dim, dim) + g_.transpose() * g_ / (noise_sd_ * noise_sd_);
  return precision.inverse();
}

double LinearGaussian::eig_joint() const { return -0.5 * log_det_spd(posterior_cov()); }

double LinearGaussian::eig_focused() const {
  return -0.5 * log_det_spd(posterior_cov().topLeftCorner(n_theta_, n_theta_));
}

double LinearGaussian::log_marginal(std::span<const double> y) const {
  return mvn_log_density(Eigen::Map<const Vector>(y.data(), y.size()), chol_marginal_);
}

double LinearGaussian::log_likelihood(std::span<const double> y, std::span<const double> x) const {
  const Eigen::Map<const Vector> y_map(y.data(), y.size()), x_map(x.data(), x.size());
  return mvn_log_density(y_map - g_ * x_map, chol_noise_);
}

double LinearGaussian::log_conditional(std::span<const double> y, std::span<const double> theta) const {
  const Eigen::Map<const Vector> y_map(y.data(), y.size()), theta_map(theta.data(), theta.size());
  return mvn_log_density(y_map - g_.leftCols(n_theta_) * theta_map, chol_conditional_);
}

// ---- Mossbauer ---------------------------------------------------------------------------------

Model mossbauer(std::span<const double> design, std::string_view poi, double noise_sd) {
  static constexpr std::array<std::string_view, 4> names = {"center", "width", "height", "offset"};
  static constexpr std::array<double, 4> mean = {0.0, 0.0, 0.0, 1.0}, sd = {1.0, 0.3, 0.3, 0.2};
  const std::size_t k = std::find(names.begin(), names.end(), poi) - names.begin();
  if (k == names.size()) throw std::invalid_argument("mossbauer: unknown parameter of interest");
  if (!std::all_of(design.begin(), design.end(), [](double d) { return std::isfinite(d); }))
    throw std::invalid_argument("mossbauer: the design must be finite");
  // Column of each natural parameter in the working vector: the parameter of interest first,
  // the others behind it in their natural order.
  std::array<std::size_t, 4> col{};
  Vector prior_mean(4), prior_sd(4);
  for (std::size_t j = 0; j < 4; ++j) {
    col[j] = j == k ? 0 : (j < k ? j + 1 : j);
    prior_mean[col[j]] = mean[j];
    prior_sd[col[j]] = sd[j];
  }
  auto forward = [d = std::vector<double>(design.begin(), design.end()), col](
                     const ConstMatrixRef& x, MatrixRef g) {
    for (Eigen::Index r = 0; r < x.rows(); ++r) {
      const double center = x(r, col[0]), inv_width2 = std::exp(-2.0 * x(r, col[1]));
      const double height = std::exp(x(r, col[2])), offset = std::exp(x(r, col[3]));
      for (std::size_t j = 0; j < d.size(); ++j) {
        const double dev = center - d[j];
        g(r, j) = offset - height / (1.0 + dev * dev * inv_width2);
      }
    }
  };
  return Model("mossbauer", std::move(prior_mean), std::move(prior_sd), 1, design.size(), noise_sd,
               std::move(forward));
}

}  // namespace lmis
