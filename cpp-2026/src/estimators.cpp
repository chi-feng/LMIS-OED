#include "lmis/estimators.hpp"

#include "lmis/student_t.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numeric>

namespace lmis {
namespace {

constexpr double nan = std::numeric_limits<double>::quiet_NaN();

// ---- shared by both estimators -----------------------------------------------------------------

// The outer samples of eq. (3.7): x_i = (theta_i, eta_i) from the prior, y_i = G(x_i) + eps_i.
struct Outer {
  Matrix x, g, y;
  std::vector<double> log_prior;  // log p(x_i)
};

Outer draw_outer(const Model& model, std::size_t n, bool sort, RandomSource& rng) {
  Outer out;
  out.x.resize(n, model.dim());
  model.sample_prior(rng, out.x);
  out.log_prior.resize(n);
  for (std::size_t i = 0; i < n; ++i) out.log_prior[i] = model.log_prior(row(out.x, i));
  if (sort) {  // by decreasing prior density (section 3.4.3); stable, so ties keep their order
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
      return out.log_prior[a] > out.log_prior[b];
    });
    Matrix x(n, model.dim());
    std::vector<double> log_prior(n);
    for (std::size_t i = 0; i < n; ++i) {
      x.row(i) = out.x.row(order[i]);
      log_prior[i] = out.log_prior[order[i]];
    }
    out.x = std::move(x);
    out.log_prior = std::move(log_prior);
  }
  out.g.resize(n, model.n_obs);
  model.forward(out.x, out.g);
  out.y.resize(n, model.n_obs);
  rng.normal(flat(out.y));
  out.y = out.g + model.noise_sd * out.y;
  return out;
}

// a * b for buffer sizes. The factors are sample sizes chosen by the caller: a product that does
// not fit would wrap around and pass for a small allocation, so it is refused. The limit is the
// largest value of Eigen's signed index type.
std::size_t checked_product(std::size_t a, std::size_t b) {
  if (b != 0 && a > static_cast<std::size_t>(std::numeric_limits<std::ptrdiff_t>::max()) / b)
    throw std::invalid_argument("sample sizes are too large");
  return a * b;
}

// A sample count rounded up to whole blocks of the density kernel.
std::size_t padded(std::size_t count) {
  return (count + TDensityKernel::block - 1) / TDensityKernel::block * TDensityKernel::block;
}

// Checks the sample sizes before anything is allocated: each at least one, and every buffer of
// the estimate addressable. `layered` adds the buffers that only layered_mis has.
Estimate start_estimate(const Model& model, Sizes size, bool layered) {
  if (size.n < 1 || size.m1 < 1 || size.m2 < 1) throw std::invalid_argument("sample sizes must be at least 1");
  const std::size_t n = size.n;
  // Samples and model outputs: at most max(n, m1, m2) rows of max(dim, n_obs) doubles.
  const std::size_t row_bytes = checked_product(std::max(model.dim(), model.n_obs), sizeof(double));
  checked_product(std::max({n, size.m1, size.m2}), row_bytes);
  if (layered) {
    // The pool of the n prior samples and n sets of m1 samples, each set padded, and the density
    // cache of at most n columns over it. Components are counted and indexed by 32-bit integers.
    const std::size_t points = padded(n) + checked_product(n, padded(size.m1));
    checked_product(checked_product(points, std::max(n, model.dim())), sizeof(double));
    if (n > static_cast<std::size_t>(std::numeric_limits<int>::max())) throw std::invalid_argument("sample sizes are too large");
  }
  Estimate est;
  est.log_ml.resize(n);
  est.log_cl.resize(n);
  est.cess_ml.resize(n);
  est.cess_cl.assign(n, nan);
  return est;
}

// The outer average of eq. (3.7). Check each log likelihood ratio before adding it to the sum.
Estimate finish_estimate(Estimate est, Outer outer, std::size_t evals_per_outer_sample) {
  const std::size_t n = est.log_ml.size();
  double sum = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double term = est.log_cl[i] - est.log_ml[i];
    if (!std::isfinite(term))
      throw SupportError(std::format("outer sample {} of {}: an inner estimate is zero or not a number", i + 1, n));
    sum += term;
  }
  est.eig = sum / static_cast<double>(n);
  est.model_evals = n * evals_per_outer_sample;
  est.x = std::move(outer.x);
  est.y = std::move(outer.y);
  return est;
}

// ---- layered multiple importance sampling ------------------------------------------------------

// Layer 1 can sum densities in linear scale when the values checked by densities_in_linear_range
// lie between linear_least and linear_most and their ratio spans at most linear_span. These
// thresholds leave room for multiplying by sample counts and dividing by the mixture density.
// Outside this range use log-sum-exp. Python's LOG_LINEAR_RANGE holds the same thresholds.
const double linear_least = std::exp(-680.0), linear_most = std::exp(670.0), linear_span = std::exp(640.0);

class LayeredSampler {
 public:
  LayeredSampler(const Model& model, Sizes size, Target target, const Options& opts,
                 RandomSource& rng);
  Estimate run();

 private:
  // A run of consecutive points of the pool: the prior samples (segment 0), or the samples of
  // q_marg^(m) (segment m + 1).
  struct Segment {
    std::size_t begin, size;
  };
  Segment segment(std::size_t s) const {
    return s == 0 ? Segment{0, prior_size_} : Segment{prior_size_ + (s - 1) * set_size_, set_size_};
  }

  void select_components(std::size_t i);
  void estimate_posterior_moments(std::size_t i);
  bool densities_in_linear_range() const;
  void log_domain_weights(std::size_t i, double log_a_prior);
  void mixture_density(std::size_t s, double* out);
  void estimate_marginal_likelihood(std::size_t i);
  void estimate_conditional_likelihood(std::size_t i);
  void replace_by_prior_draws(MatrixRef samples, bool eta_only);
  double defensive_log_density(double log_t, double log_prior) const;

  const Model& model_;
  const Sizes size_;
  const Options opts_;
  RandomSource& rng_;
  const std::size_t dim_, n_theta_, n_eta_;  // n_theta_ = dim_ for the joint EIG
  const double mix_t_;                       // (1 - delta) M1: mixture count of the t part of a q_marg
  const TDensityKernel kernel_;
  Estimate est_;
  Outer outer_;

  // Every point that can enter a mixture lives in one pool, stored coordinate-wise for the
  // density kernel: the N prior samples, then the M1 samples of each q_marg^(m) as it is built.
  // Both kinds of sets are padded to whole kernel blocks with points of weight zero.
  const std::size_t prior_size_, set_size_, pool_size_;
  std::vector<double> pool_x_;           // coordinate a of point q at [a * pool_size_ + q]
  std::vector<double> pool_prior_dens_;  // p(x)
  std::vector<double> pool_floor_;       // reused samples: N p(x) + mix_t_ t_own(x) <= L q_post(x)
  std::vector<double> pool_log_bound_;   // reused samples: log p(x) - log floor; log weight <= this + log lik
  Matrix sample_g_;                      // model outputs G(x) of the reused samples, row m M1 + j

  // The biasing distributions built so far: q_marg^(m) is row m (see t_log_density).
  Matrix comp_mean_, comp_whiten_;
  std::vector<double> comp_log_norm_, comp_norm_;  // density at the mean, log and linear

  // Cache of t densities. A column holds the densities of one component at all points of one
  // segment. Each segment lists the components it has columns for and where in the arena they
  // start; arena space is handed to a segment a chunk of columns at a time, so that the columns
  // of one segment sit together.
  struct Columns {
    std::vector<std::uint32_t> comp;
    std::vector<std::size_t> offset;
    std::size_t next = 0, room = 0;  // start of, and columns left in, the segment's current chunk
  };
  static constexpr std::size_t chunk = 16;
  std::vector<Columns> cached_;
  std::vector<double> arena_;  // reserve space up front for cached density columns

  // State of the current outer iteration.
  std::vector<double> loglik_prior_;  // log p(y_i | x_j) at every prior sample j (normalised under quirk 2a)
  double loglik_own_ = 0.0;           // log p(y_i | x_i)
  std::vector<std::size_t> reused_;   // J^(i), ascending
  Vector mean_;                       // estimated posterior mean and covariance (+ nugget)
  Matrix cov_;

  // Scratch, reused across iterations.
  std::vector<double> log_q_, weight_, dens_, scratch_columns_, zeros_, log_w_;
  std::vector<const double*> columns_;
  std::vector<std::uint32_t> column_of_;
  Matrix x_marg_, eta_, x_cond_, g_cond_;
};

LayeredSampler::LayeredSampler(const Model& model, Sizes size, Target target, const Options& opts,
                               RandomSource& rng)
    : model_(model), size_(size), opts_(opts), rng_(rng), dim_(model.dim()),
      n_theta_(target == Target::focused ? model.n_theta : model.dim()), n_eta_(dim_ - n_theta_),
      mix_t_((1.0 - opts.defensive) * static_cast<double>(size.m1)), kernel_(opts.nu, dim_),
      est_(start_estimate(model, size, true)), outer_(draw_outer(model, size.n, opts.sort, rng)),
      prior_size_(padded(size.n)), set_size_(padded(size.m1)), pool_size_(prior_size_ + size.n * set_size_) {
  const std::size_t n = size.n;
  est_.ess.resize(n);
  est_.components.resize(n);
  est_.mu.resize(n, dim_);

  pool_x_.assign(dim_ * pool_size_, 0.0);
  pool_prior_dens_.assign(pool_size_, 1.0);
  pool_floor_.assign(pool_size_, 0.0);
  pool_log_bound_.assign(pool_size_, neg_inf);
  for (std::size_t j = 0; j < n; ++j) {
    for (std::size_t a = 0; a < dim_; ++a) pool_x_[a * pool_size_ + j] = outer_.x(j, a);
    pool_prior_dens_[j] = std::exp(outer_.log_prior[j]);
  }
  sample_g_.resize(n * size.m1, model.n_obs);
  comp_mean_.resize(n, dim_);
  comp_whiten_.resize(n, dim_ * (dim_ + 1) / 2);
  comp_log_norm_.resize(n);
  comp_norm_.resize(n);

  // A segment can hold a column for each of the n components at most.
  const std::size_t budget = opts.cache_mb * (std::size_t{1} << 20) / sizeof(double);
  cached_.resize(n + 1);
  column_of_.assign(n, 0);
  zeros_.assign(std::max(prior_size_, set_size_), 0.0);
  arena_.reserve(std::min(budget, n * pool_size_));

  loglik_prior_.resize(n);
  x_marg_.resize(size.m1, dim_);
  eta_.resize(size.m2, n_eta_);
  x_cond_.resize(size.m2, dim_);
  g_cond_.resize(size.m2, model.n_obs);
}

// Algorithm 1: the loop over the outer samples.
Estimate LayeredSampler::run() {
  const std::size_t n = size_.n;
  for (std::size_t i = 0; i < n; ++i) {
    // Likelihood of y_i at every prior sample; the model outputs G(x_j) are cached.
    const auto y = row(outer_.y, i);
    for (std::size_t j = 0; j < n; ++j) loglik_prior_[j] = model_.log_lik(y, row(outer_.g, j));
    loglik_own_ = loglik_prior_[i];
    if (opts_.mixed_likelihood) {  // quirk 2a: only the prior samples' likelihoods are normalised
      const double log_sum = logsumexp(loglik_prior_);
      for (double& ll : loglik_prior_) ll -= log_sum;
    }
    try {
      select_components(i);
      estimate_posterior_moments(i);       // layer 1 (Algorithm 2)
      estimate_marginal_likelihood(i);     // layer 2, eq. (3.2)
      estimate_conditional_likelihood(i);  // layer 2, eq. (3.5)
    } catch (const SupportError& e) {
      throw SupportError(std::format("outer sample {} of {}: {}", i + 1, n, e.what()));
    }
  }
  est_.cache_bytes = arena_.size() * sizeof(double);
  const std::size_t evals = 1 + size_.m1 + (n_eta_ > 0 ? size_.m2 : 0);
  return finish_estimate(std::move(est_), std::move(outer_), evals);
}

// Before applying the pruning rule of eq. (3.17) to form J^(i), keep at most max_components - 1
// earlier proposals with the largest t densities at x_i. The prior takes one slot. With a
// defensive component both selection and pruning still use the t part alone.
void LayeredSampler::select_components(std::size_t i) {
  reused_.clear();
  const std::size_t cap = opts_.max_components - 1;  // the prior is one of the components
  if (i == 0 || cap == 0 || opts_.prune == Prune::none) return;
  const auto xi = row(outer_.x, i);
  log_q_.resize(i);
  for (std::size_t m = 0; m < i; ++m)
    log_q_[m] = t_log_density(opts_.nu, row(comp_mean_, m), row(comp_whiten_, m), comp_log_norm_[m], xi);
  reused_.resize(i);
  std::iota(reused_.begin(), reused_.end(), std::size_t{0});
  if (i > cap) {
    std::nth_element(reused_.begin(), reused_.begin() + cap, reused_.end(),
                     [&](std::size_t a, std::size_t b) { return log_q_[a] > log_q_[b]; });
    reused_.resize(cap);
    std::sort(reused_.begin(), reused_.end());
  }
  std::erase_if(reused_, [&](std::size_t m) {
    switch (opts_.prune) {
      case Prune::paper: return !(log_q_[m] > outer_.log_prior[i]);
      case Prune::ancestor: return !(log_q_[m] > outer_.log_prior[m]);  // quirk 2b
      default: return false;
    }
  });
}

// Algorithm 2: self-normalised multiple importance sampling estimate of the posterior mean and
// covariance for y_i. The N prior samples and the M1 samples of each reused q_marg^(m) are
// treated as one draw of L = N + |J| M1 points from the mixture q_post^(i) of eq. (3.18), so a
// point x has weight proportional to lik(x) p(x) / [L q_post(x)] with
//     L q_post(x) = a_prior p(x) + mix_t_ * sum_{m in J} t_m(x).
// (With a defensive component each q_marg^(m) carries delta M1 of prior mass, hence a_prior.)
//
// Each log weight has an upper bound since L q_post is at least any one of its terms.
// In exact arithmetic both exp(bound - largest bound) and the remaining factor
// [the term used for the bound] / [L q_post] are at most one.
// That factor is a ratio of densities in linear scale. With J empty it is p(x) / p(x) and is not
// computed: the weight is the likelihood, whatever the size of the prior density. With J not
// empty it is computed if the densities are in the range of the linear scale (linear_least and
// what follows it); if they are not, the same weights are formed in the log domain.
void LayeredSampler::estimate_posterior_moments(std::size_t i) {
  using Array = Eigen::Map<Eigen::ArrayXd>;
  using ConstArray = Eigen::Map<const Eigen::ArrayXd>;
  const std::size_t n = size_.n, m1 = size_.m1, k = reused_.size();
  const std::size_t total = prior_size_ + k * set_size_;  // padding included
  const auto y = row(outer_.y, i);
  const double a_prior = static_cast<double>(n) + opts_.defensive * static_cast<double>(k * m1);
  if (weight_.size() < total) weight_.resize(total), dens_.resize(total);

  // Upper bounds of the log weights, kept in weight_. Prior samples: q_post >= a_prior p / L.
  // Reused samples: q_post >= (N p + mix_t_ t_own) / L, cached when the sample was drawn.
  std::fill_n(weight_.begin(), total, neg_inf);  // padding has weight zero
  const double log_a_prior = std::log(a_prior);
  for (std::size_t j = 0; j < n; ++j) weight_[j] = loglik_prior_[j] - log_a_prior;
  for (std::size_t c = 0; c < k; ++c) {
    const std::size_t m = reused_[c];
    const double* log_bound = pool_log_bound_.data() + segment(m + 1).begin;
    double* bound = weight_.data() + prior_size_ + c * set_size_;
    for (std::size_t j = 0; j < m1; ++j) bound[j] = model_.log_lik(y, row(sample_g_, m * m1 + j)) + log_bound[j];
  }
  const double top = *std::max_element(weight_.begin(), weight_.begin() + total);
  if (!(top > neg_inf)) throw SupportError("no mixture sample has positive likelihood");
  for (std::size_t q = 0; q < total; ++q) {
    const double below_top = weight_[q] - top;
    weight_[q] = below_top > -746.0 ? std::exp(below_top) : 0.0;  // exp() underflows to zero there
  }

  // Weights, up to the common factor exp(top): one segment of the pool at a time.
  const auto weigh = [&](std::size_t s, std::size_t at, const std::vector<double>& numer, double scale) {
    const Segment seg = segment(s);
    mixture_density(s, dens_.data() + at);
    const ConstArray num(numer.data() + seg.begin, seg.size), prior(pool_prior_dens_.data() + seg.begin, seg.size);
    const ConstArray dens(dens_.data() + at, seg.size);
    Array w(weight_.data() + at, seg.size);
    w *= (scale * num) / (a_prior * prior + mix_t_ * dens);
  };
  if (k > 0 && densities_in_linear_range()) {
    weigh(0, 0, pool_prior_dens_, a_prior);
    for (std::size_t c = 0; c < k; ++c) weigh(reused_[c] + 1, prior_size_ + c * set_size_, pool_floor_, 1.0);
  } else if (k > 0) {
    log_domain_weights(i, log_a_prior);
    const double largest = *std::max_element(weight_.begin(), weight_.begin() + total);
    if (!(largest > neg_inf)) throw SupportError("no mixture sample has positive weight");
    for (std::size_t q = 0; q < total; ++q) weight_[q] = std::exp(weight_[q] - largest);
  }

  Array w(weight_.data(), total);
  w = w.isFinite().select(w, 0.0);  // 0 / 0 or a density that overflowed: weight zero
  const double sum = w.sum();
  if (!(sum > 0.0)) throw SupportError("all mixture weights vanish");
  w /= sum;
  est_.ess[i] = 1.0 / w.square().sum();
  est_.components[i] = static_cast<int>(k);

  // Weighted mean, then the weighted covariance about it, with the normalised weights of eq. (3.12).
  const auto for_each_segment = [&](const auto& visit) {
    visit(pool_x_.data(), std::span<const double>(weight_.data(), prior_size_));
    for (std::size_t c = 0; c < k; ++c)
      visit(pool_x_.data() + segment(reused_[c] + 1).begin,
            std::span<const double>(weight_.data() + prior_size_ + c * set_size_, set_size_));
  };
  mean_.setZero(dim_);
  cov_.setZero(dim_, dim_);
  for_each_segment([&](const double* x, std::span<const double> ws) { add_weighted_sum(x, pool_size_, ws, mean_); });
  for_each_segment([&](const double* x, std::span<const double> ws) { add_weighted_scatter(x, pool_size_, ws, mean_, cov_); });
  cov_ = Matrix(cov_.selfadjointView<Eigen::Upper>());
  cov_.diagonal().array() += opts_.nugget;  // regularise before forming both proposals
  est_.mu.row(i) = mean_.transpose();
}

// Whether the weights of the current mixture can be formed in linear scale (see linear_least).
// weight_ holds exp(bound - largest bound), which can round to zero.
bool LayeredSampler::densities_in_linear_range() const {
  double least = linear_most, most = linear_least;
  bool in_range = true;
  const auto include = [&](double density) {
    in_range = in_range && density >= linear_least && density <= linear_most;  // false for NaN
    least = std::min(least, density);
    most = std::max(most, density);
  };
  for (const std::size_t m : reused_) include(comp_norm_[m]);
  for (std::size_t j = 0; j < size_.n; ++j)
    if (weight_[j] > 0.0) include(pool_prior_dens_[j]);
  for (std::size_t c = 0; c < reused_.size(); ++c) {
    const double* factor = weight_.data() + prior_size_ + c * set_size_;
    const double* floor = pool_floor_.data() + segment(reused_[c] + 1).begin;
    for (std::size_t j = 0; j < size_.m1; ++j)
      if (factor[j] > 0.0) include(floor[j]);
  }
  return in_range && most <= least * linear_span;
}

// The log weights of Algorithm 2 with every density in the log domain,
//     log lik(x) + log p(x) - log sum { a_prior p(x), mix_t_ t_m(x) for m in J },
// written to weight_ in the layout of estimate_posterior_moments (padding: -inf). This path
// bypasses the density cache. The sum starts with the prior and adds the terms in ascending
// order of J, as in the Python reference.
void LayeredSampler::log_domain_weights(std::size_t i, double log_a_prior) {
  const std::size_t n = size_.n, m1 = size_.m1, k = reused_.size();
  const auto y = row(outer_.y, i);
  const double log_mix_t = std::log(mix_t_);
  std::vector<double> x(dim_), terms(k + 1);
  const auto log_weight = [&](std::size_t point, double log_lik) {
    for (std::size_t a = 0; a < dim_; ++a) x[a] = pool_x_[a * pool_size_ + point];
    const double log_prior = model_.log_prior(x);
    terms[0] = log_a_prior + log_prior;
    for (std::size_t c = 0; c < k; ++c) {
      const std::size_t m = reused_[c];
      terms[c + 1] = log_mix_t + t_log_density(opts_.nu, row(comp_mean_, m), row(comp_whiten_, m), comp_log_norm_[m], x);
    }
    const double log_w = log_lik + log_prior - logsumexp(terms);
    return std::isfinite(log_w) ? log_w : neg_inf;  // likelihood zero, or a point at infinity
  };
  std::fill_n(weight_.begin(), prior_size_ + k * set_size_, neg_inf);
  for (std::size_t j = 0; j < n; ++j) weight_[j] = log_weight(j, loglik_prior_[j]);
  for (std::size_t c = 0; c < k; ++c) {
    const std::size_t m = reused_[c], begin = segment(m + 1).begin;
    double* log_w = weight_.data() + prior_size_ + c * set_size_;
    for (std::size_t j = 0; j < m1; ++j) log_w[j] = log_weight(begin + j, model_.log_lik(y, row(sample_g_, m * m1 + j)));
  }
}

// Sum t_m(x) over m in J at every point x of segment s. A column holds one component's
// densities on that segment. Recompute uncached columns in scratch space and add them in
// the same order as cached columns.
void LayeredSampler::mixture_density(std::size_t s, double* out) {
  using Column = Eigen::Map<const Eigen::ArrayXd>;
  const Segment seg = segment(s);
  const std::size_t k = reused_.size();
  Columns& cache = cached_[s];
  if (scratch_columns_.size() < k * seg.size) scratch_columns_.resize(k * seg.size);
  columns_.resize(k);

  // Find the column of each reused component, computing the missing ones. column_of_ is a
  // scratch lookup table (component -> 1 + position in this segment's list), zero between calls.
  for (std::size_t c = 0; c < cache.comp.size(); ++c) column_of_[cache.comp[c]] = static_cast<std::uint32_t>(c + 1);
  for (std::size_t c = 0; c < k; ++c) {
    const std::size_t m = reused_[c];
    if (column_of_[m] != 0) {
      columns_[c] = arena_.data() + cache.offset[column_of_[m] - 1];
      continue;
    }
    double* fresh = scratch_columns_.data() + c * seg.size;
    if (cache.room == 0 && arena_.size() + chunk * seg.size <= arena_.capacity()) {
      cache.next = arena_.size();  // a new chunk of the arena for this segment
      cache.room = chunk;
      arena_.resize(arena_.size() + chunk * seg.size);  // within capacity, so nothing moves
    }
    if (cache.room > 0) {
      fresh = arena_.data() + cache.next;  // still zero
      cache.comp.push_back(static_cast<std::uint32_t>(m));
      cache.offset.push_back(cache.next);
      cache.next += seg.size;
      --cache.room;
    } else {
      std::fill_n(fresh, seg.size, 0.0);
    }
    kernel_.add(row(comp_mean_, m), row(comp_whiten_, m), comp_norm_[m], pool_x_.data() + seg.begin,
                pool_size_, seg.size, fresh);
    columns_[c] = fresh;
  }
  for (const std::uint32_t m : cache.comp) column_of_[m] = 0;

  // Add eight columns per pass over `out`. Pad the last group with zero columns.
  while (columns_.size() % 8 != 0) columns_.push_back(zeros_.data());
  Eigen::Map<Eigen::ArrayXd> sum(out, seg.size);
  sum.setZero();
  const auto col = [&](std::size_t c) { return Column(columns_[c], seg.size); };
  for (std::size_t c = 0; c < columns_.size(); c += 8)
    sum += ((col(c) + col(c + 1)) + (col(c + 2) + col(c + 3))) + ((col(c + 4) + col(c + 5)) + (col(c + 6) + col(c + 7)));
}

// The density of a biasing distribution with its defensive component, (1 - delta) t + delta p.
double LayeredSampler::defensive_log_density(double log_t, double log_prior) const {
  const double delta = opts_.defensive;
  return delta > 0.0 ? logaddexp(std::log1p(-delta) + log_t, std::log(delta) + log_prior) : log_t;
}

// Defensive sampling: each draw is replaced by a draw from the prior with probability delta.
void LayeredSampler::replace_by_prior_draws(MatrixRef samples, bool eta_only) {
  if (!(opts_.defensive > 0.0)) return;
  std::vector<double> u(samples.rows());
  rng_.uniform(u);
  const auto from_prior = [&](double v) { return v < opts_.defensive; };
  Matrix fresh(std::count_if(u.begin(), u.end(), from_prior), samples.cols());
  eta_only ? model_.sample_prior_eta(rng_, fresh) : model_.sample_prior(rng_, fresh);
  for (std::size_t j = 0, next = 0; j < u.size(); ++j)
    if (from_prior(u[j])) samples.row(j) = fresh.row(next++);
}

// Layer 2, eq. (3.2): p_hat(y_i | d) by importance sampling from q_marg^(i) = t_nu(mean, cov).
// The distribution, its samples and their model outputs are kept for the mixtures of later
// iterations.
void LayeredSampler::estimate_marginal_likelihood(std::size_t i) {
  const std::size_t m1 = size_.m1;
  const bool jitter = opts_.singular == Singular::jitter;
  const StudentT q(opts_.nu, mean_, cov_, jitter);
  if (jitter) cov_ = q.chol * q.chol.transpose();  // the matrix actually used, including any jitter
  comp_mean_.row(i) = q.mean.transpose();
  std::copy(q.whiten.begin(), q.whiten.end(), row(comp_whiten_, i).begin());
  comp_log_norm_[i] = q.log_norm;
  comp_norm_[i] = std::exp(q.log_norm);

  auto gs = sample_g_.middleRows(i * m1, m1);
  q.sample(rng_, x_marg_);
  replace_by_prior_draws(x_marg_, false);
  model_.forward(x_marg_, gs);

  const auto y = row(outer_.y, i);
  const double log_n = std::log(static_cast<double>(size_.n)), log_mix_t = std::log(mix_t_);
  log_w_.resize(m1);
  for (std::size_t j = 0, at = segment(i + 1).begin; j < m1; ++j, ++at) {
    const auto x = row(x_marg_, j);
    const double log_t = q.log_density(x), log_prior = model_.log_prior(x);
    const double log_lik = model_.log_lik(y, row(sample_g_, i * m1 + j));
    est_.zero_likelihood += log_lik == neg_inf;
    log_w_[j] = log_lik + log_prior - defensive_log_density(log_t, log_prior);
    // Into the pool, for layer 1 of later iterations (see estimate_posterior_moments).
    const double log_floor = logaddexp(log_n + log_prior, log_mix_t + log_t);
    for (std::size_t a = 0; a < dim_; ++a) pool_x_[a * pool_size_ + at] = x[a];
    pool_prior_dens_[at] = std::exp(log_prior);
    pool_floor_[at] = std::exp(log_floor);
    pool_log_bound_[at] = std::isfinite(log_floor) ? log_prior - log_floor : neg_inf;
  }
  est_.log_ml[i] = logsumexp(log_w_) - std::log(static_cast<double>(m1));
  est_.cess_ml[i] = ess_from_logw(log_w_);
}

// Layer 2, eq. (3.5): p_hat(y_i | theta_i, d) by importance sampling of eta from q_cond^(i).
void LayeredSampler::estimate_conditional_likelihood(std::size_t i) {
  if (n_eta_ == 0) {  // joint EIG: the conditional likelihood is the likelihood
    est_.log_cl[i] = loglik_own_;
    return;
  }
  const std::size_t nt = n_theta_, ne = n_eta_, m2 = size_.m2;
  const auto theta = row(outer_.x, i).first(nt);
  Vector cond_mean = mean_.tail(ne);
  Matrix scale = cov_.bottomRightCorner(ne, ne);
  double nu_cond = opts_.nu;
  if (opts_.cond != Cond::marginal) {
    // Condition the Gaussian with the estimated moments on theta = theta_i, eq. (3.16).
    GaussianConditional given_theta = condition_gaussian(mean_, cov_, theta);
    cond_mean = std::move(given_theta.mean);
    scale = std::move(given_theta.cov);
    if (opts_.cond == Cond::t) {  // the exact conditional of t_nu(mean, cov) is again a t
      scale *= (opts_.nu + given_theta.dist2) / (opts_.nu + static_cast<double>(nt));
      nu_cond = opts_.nu + static_cast<double>(nt);
    }
  }
  scale.diagonal().array() += opts_.nugget_cond;
  const StudentT q(nu_cond, std::move(cond_mean), scale, opts_.singular == Singular::jitter);

  q.sample(rng_, eta_);
  replace_by_prior_draws(eta_, true);
  x_cond_.leftCols(nt).rowwise() = outer_.x.row(i).head(nt);
  x_cond_.rightCols(ne) = eta_;
  model_.forward(x_cond_, g_cond_);

  const auto y = row(outer_.y, i);
  log_w_.resize(m2);
  for (std::size_t j = 0; j < m2; ++j) {
    const auto eta = row(eta_, j);
    const double log_prior = model_.log_prior_eta(eta), log_lik = model_.log_lik(y, row(g_cond_, j));
    est_.zero_likelihood += log_lik == neg_inf;
    log_w_[j] = log_lik + log_prior - defensive_log_density(q.log_density(eta), log_prior);
  }
  est_.log_cl[i] = logsumexp(log_w_) - std::log(static_cast<double>(m2));
  est_.cess_cl[i] = ess_from_logw(log_w_);
}

}  // namespace

Estimate nested_mc(const Model& model, Sizes size, Target target, RandomSource& rng, bool sort) {
  const std::size_t n = size.n, m1 = size.m1, m2 = size.m2, dim = model.dim();
  const std::size_t nt = model.n_theta, ne = target == Target::focused ? dim - nt : 0;
  Estimate est = start_estimate(model, size, false);
  Outer outer = draw_outer(model, n, sort, rng);
  Matrix x(m1, dim), g(m1, model.n_obs), eta(m2, ne), x_cond(m2, dim), g_cond(m2, model.n_obs);
  std::vector<double> loglik(std::max(m1, m2));
  for (std::size_t i = 0; i < n; ++i) {
    const auto y = row(outer.y, i);
    // Marginal likelihood, eq. (3.2) with q_marg = prior: the weights are one.
    model.sample_prior(rng, x);
    model.forward(x, g);
    for (std::size_t j = 0; j < m1; ++j) loglik[j] = model.log_lik(y, row(g, j));
    const std::span<const double> ml(loglik.data(), m1);
    est.zero_likelihood += std::count(ml.begin(), ml.end(), neg_inf);
    est.log_ml[i] = logsumexp(ml) - std::log(static_cast<double>(m1));
    est.cess_ml[i] = ess_from_logw(ml);
    if (ne == 0) {  // joint EIG: the conditional likelihood is the likelihood
      est.log_cl[i] = model.log_lik(y, row(outer.g, i));
      continue;
    }
    // Conditional likelihood, eq. (3.5) with q_cond = p(eta | theta_i).
    model.sample_prior_eta(rng, eta);
    x_cond.leftCols(nt).rowwise() = outer.x.row(i).head(nt);
    x_cond.rightCols(ne) = eta;
    model.forward(x_cond, g_cond);
    for (std::size_t j = 0; j < m2; ++j) loglik[j] = model.log_lik(y, row(g_cond, j));
    const std::span<const double> cl(loglik.data(), m2);
    est.zero_likelihood += std::count(cl.begin(), cl.end(), neg_inf);
    est.log_cl[i] = logsumexp(cl) - std::log(static_cast<double>(m2));
    est.cess_cl[i] = ess_from_logw(cl);
  }
  return finish_estimate(std::move(est), std::move(outer), 1 + m1 + (ne > 0 ? m2 : 0));
}

double exact_inner_eig(const LinearGaussian& model, const Estimate& estimate, Target target) {
  const std::size_t n = estimate.x.rows(), n_theta = model.n_theta();
  double sum = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const auto x = row(estimate.x, i), y = row(estimate.y, i);
    sum += (target == Target::focused ? model.log_conditional(y, x.first(n_theta)) : model.log_likelihood(y, x)) -
           model.log_marginal(y);
  }
  return sum / static_cast<double>(n);
}

Estimate layered_mis(const Model& model, Sizes size, Target target, const Options& options,
                     RandomSource& rng) {
  validate(options);
  return LayeredSampler(model, size, target, options, rng).run();
}

}  // namespace lmis
