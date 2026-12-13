// Nested Monte Carlo estimators of the expected information gain (EIG) of an experiment,
// after Feng & Marzouk, "A layered multiple importance sampling scheme for focused optimal
// Bayesian experimental design" (arXiv:1903.11187). Section, equation and algorithm numbers in
// the comments are those of the arXiv version.
//
// All estimators have the form of eq. (3.7),
//
//     U_hat(d) = (1/N) sum_i { log p_hat(y_i | theta_i, d) - log p_hat(y_i | d) },
//
// and differ only in the biasing distributions of the two inner importance sampling estimators:
//
//     nested_mc   the prior (weights identically one);
//     layered_mis multivariate t distributions centred on posterior moments that are estimated
//                 by multiple importance sampling from samples already drawn (Algorithms 1-2).
//                 With Prune::none nothing is reused and the moments come from the N prior
//                 samples alone: single importance sampling.
//
// Target::focused estimates the EIG in the parameters of interest theta, with the nuisance
// parameters eta integrated out; Target::joint the EIG in all parameters, for which the
// conditional likelihood is the likelihood itself and needs no inner estimator.
// Cost in forward-model evaluations is N (1 + M1), plus N M2 when integrating out eta.
#pragma once

#include "lmis/linalg.hpp"
#include "lmis/models.hpp"
#include "lmis/random.hpp"

#include <limits>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace lmis {

enum class Target { focused, joint };

/// Which earlier biasing distributions q_marg^(m), m < i, enter the mixture of iteration i.
enum class Prune {
  paper,     ///< q_marg^(m)(x_i) > p(x_i): eq. (3.17), as printed
  ancestor,  ///< q_marg^(m)(x_i) > p(x_m) in older versions of src/ ("quirk 2b")
  all,       ///< every candidate within the component cap
  none       ///< no reuse: single importance sampling
};

/// Biasing distribution q_cond of the conditional likelihood.
enum class Cond {
  gaussian,  ///< t_nu with the Gaussian-conditional moments: eq. (3.16), as printed
  t,         ///< the exact conditional of q_marg, a t with nu + n_theta degrees of freedom
  marginal   ///< the eta-marginal of q_marg
};

/// What to do if Cholesky factorisation of a proposal scale matrix fails.
enum class Singular {
  raise,  ///< throw SupportError: the support condition fails
  jitter  ///< retry with increasing diagonal shifts
};

/// Options for Algorithms 1 and 2. The defaults add a covariance nugget and a component cap.
struct Options {
  /// Degrees of freedom of the multivariate t proposals. The paper gives 2.5 after eq. (3.15).
  double nu = 2.5;
  /// Diagonal shift of the posterior covariance from Algorithm 2 before forming both proposals.
  double nugget = 1e-3;
  /// Extra diagonal shift of the conditional scale matrix only.
  double nugget_cond = 0.0;
  Singular singular = Singular::raise;
  /// delta in [0, 1): every inner biasing distribution becomes (1 - delta) t_nu + delta prior
  /// (for q_cond, use p(eta | theta_i)). For delta > 0 the prior/proposal ratio is at most 1 / delta.
  double defensive = 0.0;
  /// Process the outer samples by decreasing prior density (section 3.4.3).
  bool sort = true;
  Prune prune = Prune::paper;
  /// Cap on the number of mixture components, the prior included. The candidates are the earlier
  /// distributions with the largest q_marg^(m)(x_i); the prune test is applied to those.
  int max_components = 100;
  /// "Quirk 2a" of older versions of src/: in the self-normalised weights the likelihoods of the N
  /// prior samples are divided by their sum while those of the reused samples are left raw.
  bool mixed_likelihood = false;
  Cond cond = Cond::gaussian;
  /// Budget for cached t densities in MiB per estimate. Zero disables caching.
  std::size_t cache_mb = 512;

  static constexpr int no_cap = std::numeric_limits<int>::max();
};

/// A named option set; throws std::invalid_argument for an unknown name.
///   printed         default pruning from eq. (3.17), a 1e-3 nugget and a 100-component cap
///   quirk_2a, quirk_2b, quirks   older likelihood weighting, pruning or both
///   ancestor_2015   both quirks and an extra 1e-3 shift for q_cond
///   printed_nocap, quirks_nocap   without the cap on mixture components
///   single_is       no reuse of earlier samples
Options named_options(std::string_view name);
std::span<const std::string_view> option_set_names();

/// Sets one switch from text, e.g. ("prune", "ancestor") or ("nugget", "1e-2"); the keys are the
/// member names of Options. Throws std::invalid_argument for an unknown key or a bad value.
void set_option(Options& options, std::string_view key, std::string_view value);
/// "key=value" pairs of every switch, in a form set_option reads back.
std::string to_string(const Options& options);
/// Throws std::invalid_argument if a switch is out of range.
void validate(const Options& options);

/// Sample sizes, each at least one: N outer samples, M1 inner samples for the marginal
/// likelihood, M2 for the conditional likelihood (not used for Target::joint).
struct Sizes {
  std::size_t n, m1, m2;
};

/// An EIG estimate with per-outer-sample diagnostics, in the order the samples were processed.
struct Estimate {
  double eig = 0.0;             ///< U_hat(d), eq. (3.7)
  std::size_t model_evals = 0;  ///< forward-model evaluations spent
  /// Inner samples for which Model::log_lik returned negative infinity.
  std::size_t zero_likelihood = 0;
  std::vector<double> log_ml;   ///< log p_hat(y_i | d)
  std::vector<double> log_cl;   ///< log p_hat(y_i | theta_i, d)
  std::vector<double> cess_ml;  ///< effective sample size of the marginal-likelihood weights
  std::vector<double> cess_cl;  ///< same for the conditional likelihood (NaN for Target::joint)
  Matrix x, y;                  ///< outer samples (theta_i, eta_i) and data y_i, one per row
  // LMIS only (empty for nested_mc):
  std::vector<double> ess;        ///< effective sample size of the self-normalised mixture weights
  std::vector<int> components;    ///< |J^(i)|: earlier distributions reused, the prior not counted
  Matrix mu;                      ///< estimated posterior means, one per row
  std::size_t cache_bytes = 0;    ///< memory the density cache ended up using (see Options::cache_mb)
};

/// Nested Monte Carlo with M1 fresh prior samples per outer sample and M2 fresh draws of eta
/// when integrating out nuisance parameters. `sort` orders the outer draws before adding noise.
/// Throws SupportError for a non-finite log likelihood ratio at any outer sample.
Estimate nested_mc(const Model& model, Sizes size, Target target, RandomSource& rng,
                   bool sort = false);

/// Layered multiple importance sampling (Algorithms 1 and 2).
/// Layer 1 (biased, self-normalised): at outer iteration i the posterior mean and covariance for
/// y_i are estimated from the N prior samples and the M1-sample sets of the earlier biasing
/// distributions selected by `options.prune`, weighted with the balance heuristic.
/// Layer 2 (unbiased given layer 1): fresh samples from q_marg^(i) = t_nu(mean, cov + nugget I)
/// and from q_cond^(i) give the marginal and conditional likelihood estimates.
/// Throws SupportError if the mixture weights cannot be normalised, a scale matrix cannot be
/// factored (see Options::singular) or an outer sample gives a non-finite log likelihood ratio.
Estimate layered_mis(const Model& model, Sizes size, Target target, const Options& options,
                     RandomSource& rng);

/// The estimate with exact inner quantities on the outer samples of `estimate` (linear-Gaussian
/// model only): the limit of perfect biasing distributions. Its expectation is the true EIG, so
/// estimate.eig minus this value estimates the bias of the inner estimators free of outer-loop
/// noise.
double exact_inner_eig(const LinearGaussian& model, const Estimate& estimate, Target target);

}  // namespace lmis
