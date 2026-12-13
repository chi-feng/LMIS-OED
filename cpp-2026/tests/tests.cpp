// Tests of the lmis library.   Usage: tests <data-dir> [group]
//
//   unit         deterministic building blocks against values exported from Python/scipy
//                (tests/data/reference.txt, written by tests/make_reference.py), and the samplers
//   exact        replay NumPy draws against Python estimates or an expected SupportError,
//                then check rescaled and high-dimensional models
//   statistical  the estimators with their own generator against closed forms (linear-Gaussian,
//                4-D and 8-D) and the Mossbauer reference value, plus seeding and thread checks
#include "lmis/estimators.hpp"
#include "lmis/models.hpp"
#include "lmis/parallel.hpp"
#include "lmis/student_t.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <numbers>
#include <source_location>
#include <sstream>
#include <string>
#include <vector>

namespace {

using namespace lmis;
using Values = std::vector<double>;

// ---- a minimal test harness --------------------------------------------------------------------

// |got - want| <= tol * max(1, |want|). An expected value that is not finite must be reproduced
// exactly: with |want| infinite that bound is infinite too and would accept any number.
bool close(double got, double want, double tol) {
  return got == want || (std::isfinite(want) && std::abs(got - want) <= tol * std::max(1.0, std::abs(want)));
}

struct Check {
  int count = 0, failed = 0;

  void that(bool ok, std::string_view what, std::source_location at = std::source_location::current()) {
    ++count;
    if (ok) return;
    ++failed;
    std::cout << std::format("  FAILED line {}: {}\n", at.line(), what);
  }
  // close(got, want, tol): within the tolerance; infinities must be identical.
  void near(double got, double want, double tol, std::string_view what,
            std::source_location at = std::source_location::current()) {
    that(close(got, want, tol), std::format("{}: got {:.17g}, want {:.17g} (difference {:.3g}, tolerance {:.3g})", what, got,
                                            want, got - want, tol),
         at);
  }
  void near(std::span<const double> got, std::span<const double> want, double tol, std::string_view what,
            std::source_location at = std::source_location::current()) {
    if (got.size() != want.size()) return that(false, std::format("{}: {} values, want {}", what, got.size(), want.size()), at);
    for (std::size_t i = 0; i < got.size(); ++i)
      if (!close(got[i], want[i], tol)) return near(got[i], want[i], tol, std::format("{}[{}]", what, i), at);
    that(true, what, at);
  }
  template <class Error, class Action>
  void throws(Action&& action, std::string_view what, std::source_location at = std::source_location::current()) {
    try {
      action();
    } catch (const Error&) {
      return that(true, what, at);
    } catch (const std::exception& e) {
      return that(false, std::format("{}: wrong exception: {}", what, e.what()), at);
    }
    that(false, std::format("{}: no exception", what), at);
  }
};

// ---- the reference file ------------------------------------------------------------------------

struct Draw {
  char kind;  // n(ormal), c(hi-square), u(niform)
  double dof, value;
};

struct Case {
  std::string name, tape;
  std::vector<std::string> model, run, options;
  std::map<std::string, Values> expect;
};

struct Reference {
  std::map<std::string, Values> vec;
  std::map<std::string, std::vector<Draw>> tapes;
  std::vector<Case> cases;

  const Values& at(const std::string& name) const {
    const auto it = vec.find(name);
    if (it == vec.end()) throw std::runtime_error("reference vector missing: " + name);
    return it->second;
  }
};

Values read_values(std::istringstream& line) {
  std::size_t n = 0;
  line >> n;
  Values values(n);
  for (double& v : values) {
    std::string text;
    line >> text;
    v = std::strtod(text.c_str(), nullptr);  // reads "inf", "-inf" and "nan" too
  }
  if (!line) throw std::runtime_error("reference file: short record");
  return values;
}

Reference load_reference(const std::string& path) {
  std::ifstream file(path);
  if (!file) throw std::runtime_error("cannot open " + path);
  Reference ref;
  std::vector<Draw>* tape = nullptr;
  for (std::string text; std::getline(file, text);) {
    std::istringstream line(text);
    std::string kind, word;
    line >> kind;
    if (kind == "vec") {
      line >> word;
      ref.vec[word] = read_values(line);
    } else if (kind == "tape") {
      line >> word;
      tape = &ref.tapes[word];
    } else if (kind == "draw") {
      char what = 0;
      double dof = 0.0;
      line >> what;
      if (what == 'c') line >> dof;
      for (const double v : read_values(line)) tape->push_back({what, dof, v});
    } else if (kind == "case") {
      ref.cases.emplace_back();
      line >> ref.cases.back().name;
    } else if (kind == "model" || kind == "run" || kind == "options") {
      Case& c = ref.cases.back();
      auto& words = kind == "model" ? c.model : kind == "run" ? c.run : c.options;
      while (line >> word) words.push_back(word);
    } else if (kind == "use_tape") {
      line >> ref.cases.back().tape;
    } else if (kind == "expect") {
      line >> word;
      ref.cases.back().expect[word] = read_values(line);
    }
  }
  return ref;
}

Matrix as_matrix(const Values& v, std::size_t rows, std::size_t cols) {
  if (v.size() != rows * cols) throw std::runtime_error("reference vector has the wrong size");
  return Eigen::Map<const Matrix>(v.data(), rows, cols);
}
Vector as_vector(const Values& v) { return Eigen::Map<const Vector>(v.data(), v.size()); }
Values flat_copy(const Matrix& m) { return Values(m.data(), m.data() + m.size()); }

/// Replays a recorded random stream and insists that the numbers are asked for in the recorded
/// order: a normal where the reference drew a chi-square is an error, not a different sample.
class Tape final : public RandomSource {
 public:
  explicit Tape(const std::vector<Draw>& draws) : draws_(draws) {}
  void normal(std::span<double> out) override { take('n', 0.0, out); }
  void chi_square(double dof, std::span<double> out) override { take('c', dof, out); }
  void uniform(std::span<double> out) override { take('u', 0.0, out); }
  bool exhausted() const { return pos_ == draws_.size(); }

 private:
  void take(char kind, double dof, std::span<double> out) {
    for (double& value : out) {
      if (pos_ == draws_.size()) throw std::runtime_error("tape: more draws requested than recorded");
      const Draw& d = draws_[pos_];
      if (d.kind != kind || std::abs(d.dof - dof) > 1e-12)
        throw std::runtime_error(std::format("tape: draw {} is '{}' (dof {}), but '{}' (dof {}) was requested", pos_,
                                             d.kind, d.dof, kind, dof));
      value = d.value;
      ++pos_;
    }
  }
  const std::vector<Draw>& draws_;
  std::size_t pos_ = 0;
};

// ---- unit: deterministic building blocks -------------------------------------------------------

// The comparison the other tests rely on.
void test_comparison(Check& t, const Reference&) {
  const double inf = std::numeric_limits<double>::infinity();
  t.that(close(1.0, 1.0 + 1e-12, 1e-9) && close(-5e9, -5e9 - 1.0, 1e-9) && close(0.0, 1e-10, 1e-9) && close(inf, inf, 0.0) &&
             close(-inf, -inf, 1e-9),
         "accepted: values within the tolerance, and an infinity for the same infinity");
  t.that(!close(1.0, 1.1, 1e-9) && !close(1.0, inf, 1e-9) && !close(-inf, inf, 1e-9) && !close(inf, -inf, 1.0) &&
             !close(1.0, std::nan(""), 1e-9),
         "refused: values outside the tolerance, a finite value or the other infinity for an infinity, and NaN");
}

void test_log_sums(Check& t, const Reference& ref) {
  for (const std::string tag : {"a", "b", "c", "d"}) {
    const Values& in = ref.at("lse_" + tag + ".in");
    t.near(logsumexp(in), ref.at("lse_" + tag + ".out")[0], 1e-14, "logsumexp " + tag);
    t.near(ess_from_logw(in), ref.at("lse_" + tag + ".ess")[0], 1e-13, "ess_from_logw " + tag);
  }
  t.near(logsumexp({}), neg_inf, 0.0, "logsumexp of nothing");
  const Values& pairs = ref.at("logaddexp.in");
  for (std::size_t i = 0; i < pairs.size() / 2; ++i)
    t.near(logaddexp(pairs[2 * i], pairs[2 * i + 1]), ref.at("logaddexp.out")[i], 1e-15, "logaddexp");
}

void test_t_distribution(Check& t, const Reference& ref) {
  for (const std::string tag : {"a", "b", "c", "d", "e", "f"}) {
    const std::string key = "t_" + tag;
    const double nu = ref.at(key + ".nu")[0];
    const Values& mean = ref.at(key + ".mean");
    const std::size_t p = mean.size(), n = 40;
    const Matrix x = as_matrix(ref.at(key + ".x"), n, p);
    const Values& want = ref.at(key + ".logpdf");
    t.near(t_logconst(nu, p), ref.at(key + ".logconst")[0], 1e-13, key + " constant");

    const StudentT q(nu, as_vector(mean), as_matrix(ref.at(key + ".scale"), p, p));
    Values got(n);
    for (std::size_t j = 0; j < n; ++j) got[j] = q.log_density(row(x, j));
    t.near(got, want, 1e-11, key + " log density against scipy");

    // The batch kernel gives the same densities (linear scale, points stored coordinate-wise),
    // and adds to what is already in the accumulator.
    Values points(p * n), dens(n, 0.0);
    for (std::size_t j = 0; j < n; ++j)
      for (std::size_t a = 0; a < p; ++a) points[a * n + j] = x(j, a);
    const TDensityKernel kernel(nu, p);
    kernel.add(mean, q.whiten, std::exp(q.log_norm), points.data(), n, n, dens.data());
    for (std::size_t j = 0; j < n; ++j) got[j] = std::log(dens[j]);
    t.near(got, want, 1e-11, key + " kernel against scipy");
    const Values once = dens;
    kernel.add(mean, q.whiten, std::exp(q.log_norm), points.data(), n, n, dens.data());
    for (std::size_t j = 0; j < n; ++j) got[j] = dens[j] / once[j];
    t.near(got, Values(n, 2.0), 1e-15, key + " kernel accumulates");
  }
  // The support condition: a singular scale matrix is refused, or floored on request.
  Matrix singular = Matrix::Ones(3, 3);
  t.throws<SupportError>([&] { StudentT(2.5, Vector::Zero(3), singular); }, "singular scale matrix");
  t.throws<SupportError>([&] { StudentT(2.5, Vector::Zero(3), Matrix::Constant(3, 3, std::nan(""))); }, "NaN scale matrix");
  const StudentT floored(2.5, Vector::Zero(3), singular, true);
  t.that(std::isfinite(floored.log_norm), "jitter makes a singular scale matrix usable");
}

void test_moments(Check& t, const Reference& ref) {
  const Values& x = ref.at("moments.x");
  const Values& w = ref.at("moments.w");
  const std::size_t n = w.size(), p = x.size() / n, half = n / 2;
  // accumulated over two pieces, as the estimator does over the segments of its sample pool
  Vector mean = Vector::Zero(p);
  add_weighted_sum(x.data(), n, {w.data(), half}, mean);
  add_weighted_sum(x.data() + half, n, {w.data() + half, n - half}, mean);
  t.near({mean.data(), p}, ref.at("moments.mean"), 1e-14, "weighted mean");
  Matrix cov = Matrix::Zero(p, p);
  add_weighted_scatter(x.data(), n, {w.data(), half}, mean, cov);
  add_weighted_scatter(x.data() + half, n, {w.data() + half, n - half}, mean, cov);
  cov = Matrix(cov.selfadjointView<Eigen::Upper>());
  t.near(flat_copy(cov), ref.at("moments.cov"), 1e-13, "weighted covariance");
}

void test_gaussian_conditional(Check& t, const Reference& ref) {
  for (const std::string tag : {"a", "b"}) {
    const std::string key = "cond_" + tag;
    const Values& mean = ref.at(key + ".mean_in");
    const std::size_t p = mean.size();
    const auto c = condition_gaussian(as_vector(mean), as_matrix(ref.at(key + ".cov_in"), p, p), ref.at(key + ".theta"));
    t.near({c.mean.data(), static_cast<std::size_t>(c.mean.size())}, ref.at(key + ".mean"), 1e-12, key + " mean");
    t.near(flat_copy(c.cov), ref.at(key + ".cov"), 1e-12, key + " covariance");
    t.near(c.dist2, ref.at(key + ".dist2")[0], 1e-12, key + " distance");
  }
}

// Model densities and forward map at the rows of x against the Python values.
void check_model(Check& t, const Reference& ref, const std::string& key, const Model& model, std::size_t rows) {
  const std::size_t p = model.dim(), ny = model.n_obs;
  const Matrix x = as_matrix(ref.at(key + ".x"), ref.at(key + ".x").size() / p, p);
  const Matrix y = as_matrix(ref.at(key + ".y"), rows, ny);
  Matrix g(x.rows(), ny);
  model.forward(x, g);
  t.near(flat_copy(g.topRows(rows)), ref.at(key + ".forward"), 1e-13, key + " forward model");
  Values log_lik, log_prior, log_prior_eta;
  for (std::size_t i = 0; i < rows; ++i) {
    log_lik.push_back(model.log_lik(row(y, i), row(g, i)));
    log_prior.push_back(model.log_prior(row(x, i)));
    log_prior_eta.push_back(model.log_prior_eta(row(x, i).subspan(model.n_theta)));
  }
  for (std::size_t i = rows; i < static_cast<std::size_t>(x.rows()); ++i) log_lik.push_back(model.log_lik(row(y, 0), row(g, i)));
  t.near(log_lik, ref.at(key + ".log_lik"), 1e-12, key + " log likelihood");
  t.near(log_prior, ref.at(key + ".log_prior"), 1e-13, key + " log prior");
  t.near(log_prior_eta, ref.at(key + ".log_prior_eta"), 1e-13, key + " log prior of eta");
}

void test_linear_gaussian(Check& t, const Reference& ref) {
  struct Setup {
    std::size_t n;
    double d;
    std::size_t n_theta;
    const char* key;
  };
  for (const Setup& s : {Setup{2, 0.5, 1, "lg_2_0.5_1"}, Setup{4, 0.8, 1, "lg_4_0.8_1"}, Setup{4, 0.3, 2, "lg_4_0.3_2"},
                         Setup{8, 0.8, 1, "lg_8_0.8_1"}}) {
    const std::string key = s.key;
    const LinearGaussian lg(s.n, s.d, 5.0, 0.4, s.n_theta);
    const Model model = lg.model();
    t.near(Values{lg.eig_joint(), lg.eig_focused()}, ref.at(key + ".eig"), 1e-12, key + " closed-form EIG");
    t.near(flat_copy(lg.posterior_cov()), ref.at(key + ".posterior_cov"), 1e-13, key + " posterior covariance");
    check_model(t, ref, key, model, 5);
    const Matrix x = as_matrix(ref.at(key + ".x"), 5, s.n), y = as_matrix(ref.at(key + ".y"), 5, s.n);
    Values marginal, conditional, likelihood;
    for (std::size_t i = 0; i < 5; ++i) {
      marginal.push_back(lg.log_marginal(row(y, i)));
      conditional.push_back(lg.log_conditional(row(y, i), row(x, i).first(s.n_theta)));
      likelihood.push_back(lg.log_likelihood(row(y, i), row(x, i)));
    }
    t.near(marginal, ref.at(key + ".log_marginal"), 1e-12, key + " exact log marginal likelihood");
    t.near(conditional, ref.at(key + ".log_conditional"), 1e-12, key + " exact log conditional likelihood");
    t.near(likelihood, ref.at(key + ".log_lik"), 1e-12, key + " exact log likelihood");
  }
}

void test_mossbauer(Check& t, const Reference& ref) {
  const Values design = {-1.3, 0.4, 2.1};
  for (const std::string poi : {"center", "width", "height", "offset"}) {
    const std::string key = "moss_" + poi;
    const Model model = mossbauer(design, poi);
    t.near({model.prior_mean.data(), 4}, ref.at(key + ".prior_mean"), 0.0, key + " prior mean");
    t.near({model.prior_sd.data(), 4}, ref.at(key + ".prior_sd"), 0.0, key + " prior sd");
    check_model(t, ref, key, model, 5);  // the sixth row overflows exp(): likelihood zero
  }
  t.throws<std::invalid_argument>([&] { mossbauer(design, "depth"); }, "unknown parameter of interest");
}

void test_options(Check& t, const Reference&) {
  const Options printed;
  t.that(to_string(named_options("printed")) == to_string(printed), "printed is the default");
  const Options quirks = named_options("quirks");
  t.that(quirks.prune == Prune::ancestor && quirks.mixed_likelihood && quirks.nugget_cond == 0.0, "quirks");
  const Options old = named_options("ancestor_2015");
  t.that(old.prune == Prune::ancestor && old.mixed_likelihood && old.nugget_cond == 1e-3, "ancestor_2015");
  t.that(named_options("single_is").prune == Prune::none, "single_is");
  t.that(named_options("printed_nocap").max_components == Options::no_cap, "printed_nocap");
  t.that(option_set_names().size() == 8, "eight named sets");
  for (const auto name : option_set_names()) {  // the text form reads back
    const Options a = named_options(name);
    Options b;
    std::istringstream words(to_string(a));
    for (std::string word; words >> word;) set_option(b, word.substr(0, word.find('=')), word.substr(word.find('=') + 1));
    t.that(to_string(a) == to_string(b), std::format("text round trip of {}", name));
  }
  Options o;
  set_option(o, "max_components", "none");
  set_option(o, "cond", "t");
  set_option(o, "nugget", "1e-2");
  t.that(o.max_components == Options::no_cap && o.cond == Cond::t && o.nugget == 0.01, "set_option");
  t.throws<std::invalid_argument>([&] { set_option(o, "prune", "sometimes"); }, "bad value");
  t.throws<std::invalid_argument>([&] { set_option(o, "nuget", "1"); }, "unknown key");
  t.throws<std::invalid_argument>([&] { set_option(o, "nu", "2.5x"); }, "trailing characters");
  t.throws<std::invalid_argument>([&] { named_options("printed2"); }, "unknown set");
  for (const auto& [key, value] : {std::pair{"defensive", "1"}, std::pair{"nugget", "-1"}, std::pair{"nu", "0"},
                                   std::pair{"nu", "inf"}, std::pair{"nugget", "inf"}, std::pair{"nugget_cond", "inf"}}) {
    Options bad;
    set_option(bad, key, value);
    t.throws<std::invalid_argument>([&] { validate(bad); }, std::format("validate {}={}", key, value));
  }
}

// Sample sizes whose buffer sizes do not fit in the address space are refused as invalid
// arguments before anything is allocated, instead of wrapping around to a small allocation.
void test_size_limits(Check& t, const Reference&) {
  const Model model = LinearGaussian(4, 0.8).model();
  const std::size_t most = std::numeric_limits<std::size_t>::max(), half = most / 2 + 1;  // half = 2^63
  Rng rng(1);
  for (const Sizes size : {Sizes{2, half, 1}, Sizes{1, most, 1}, Sizes{2, 2, half}, Sizes{half, 1, 1}}) {
    const std::string sizes = std::format("N = {}, M1 = {}, M2 = {}", size.n, size.m1, size.m2);
    t.throws<std::invalid_argument>([&] { layered_mis(model, size, Target::focused, {}, rng); }, "layered_mis, " + sizes);
    t.throws<std::invalid_argument>([&] { nested_mc(model, size, Target::focused, rng); }, "nested_mc, " + sizes);
  }
}

// Settings that are not finite are refused when a model is built, and an estimate that is not
// finite is an error, not a result.
void test_non_finite(Check& t, const Reference&) {
  const double inf = std::numeric_limits<double>::infinity(), nan = std::nan("");
  const Values design = {-1.3, 0.0, 1.3};
  t.throws<std::invalid_argument>([&] { LinearGaussian(4, nan); }, "linear-Gaussian model: d is NaN");
  t.throws<std::invalid_argument>([&] { LinearGaussian(4, 0.8, inf); }, "linear-Gaussian model: k is infinite");
  t.throws<std::invalid_argument>([&] { LinearGaussian(4, 0.8, 5.0, nan); }, "linear-Gaussian model: noise is NaN");
  t.throws<std::invalid_argument>([&] { LinearGaussian(4, 0.8, 5.0, inf); }, "linear-Gaussian model: noise is infinite");
  t.throws<std::invalid_argument>([&] { LinearGaussian(4, 0.8, 5.0, 0.0); }, "linear-Gaussian model: noise is zero");
  t.throws<std::invalid_argument>([&] { mossbauer(Values{nan, 0.0, 1.3}); }, "Mossbauer model: a design point is NaN");
  t.throws<std::invalid_argument>([&] { mossbauer(Values{-1.3, inf}); }, "Mossbauer model: a design point is infinite");
  t.throws<std::invalid_argument>([&] { mossbauer(design, "center", inf); }, "Mossbauer model: noise is infinite");
  const auto model = [](double prior_mean, double prior_sd, double noise_sd) {
    return Model("identity", Vector::Constant(2, prior_mean), Vector::Constant(2, prior_sd), 1, 1, noise_sd,
                 [](const ConstMatrixRef& x, MatrixRef g) { g.col(0) = x.col(0); });
  };
  t.that(model(0.0, 1.0, 0.5).dim() == 2, "a model with finite settings is accepted");
  t.throws<std::invalid_argument>([&] { model(nan, 1.0, 0.5); }, "model: a prior mean is NaN");
  t.throws<std::invalid_argument>([&] { model(0.0, inf, 0.5); }, "model: a prior standard deviation is infinite");
  t.throws<std::invalid_argument>([&] { model(0.0, 1.0, inf); }, "model: noise is infinite");

  // A forward map that works for the outer samples (its first call) and returns NaN afterwards:
  // every inner sample has likelihood zero, so both inner estimates are zero and their logarithms
  // do not exist. That is a failed estimate, not an EIG of infinity or NaN.
  const auto failing = [] {
    return Model("failing", Vector::Zero(2), Vector::Ones(2), 1, 1, 0.5,
                 [calls = std::make_shared<int>(0)](const ConstMatrixRef& x, MatrixRef g) {
                   g.col(0) = x.col(0);
                   if (++*calls > 1) g.setConstant(std::nan(""));
                 });
  };
  Rng rng(3);
  t.throws<SupportError>([&] { layered_mis(failing(), {6, 3, 3}, Target::focused, {}, rng); },
                         "layered_mis: inner estimates of zero");
  t.throws<SupportError>([&] { layered_mis(failing(), {6, 3, 3}, Target::joint, {}, rng); },
                         "layered_mis, joint: a marginal likelihood estimate of zero");
  t.throws<SupportError>([&] { nested_mc(failing(), {6, 3, 3}, Target::focused, rng); }, "nested_mc: inner estimates of zero");
}

// Every replicate's result is stored by the thread that computed it, so each needs storage of its
// own. For a task that returns bool that rules out std::vector<bool>, whose elements are bits of
// shared words: threads writing neighbouring results would overwrite each other's.
void test_replicate_results(Check& t, const Reference&) {
  const std::size_t reps = 1'000'000;
  const std::vector<bool> flags = run_replicates(reps, 1, 4, [](Rng&) { return true; });
  const auto lost = std::count(flags.begin(), flags.end(), false);
  t.that(flags.size() == reps && lost == 0, std::format("bool results on four threads: {} of {} lost", lost, reps));
  // The results are those of the replicates' own streams, in replicate order, on any thread count.
  const auto draw = [](Rng& rng) {
    double u = 0.0;
    rng.uniform({&u, 1});
    return u < 0.5;
  };
  const std::vector<bool> one = run_replicates(100'000, 7, 1, draw), four = run_replicates(100'000, 7, 4, draw);
  const auto heads = std::count(one.begin(), one.end(), true);
  t.that(one == four, "bool results do not depend on the thread count");
  t.that(heads > 49'000 && heads < 51'000, std::format("bool results follow the task: {} of 100000 true", heads));
}

// ---- unit: the generator and the samplers ------------------------------------------------------
// These are sanity checks of our own samplers with tolerances of about five standard errors.

double normal_cdf(double x) { return 0.5 * std::erfc(-x / std::numbers::sqrt2); }

void test_generator(Check& t, const Reference&) {
  const std::size_t n = 2'000'000;
  Values a(1000), b(1000), c(1000);
  Rng(7, 3).normal(a);
  Rng(7, 3).normal(b);
  Rng(7, 4).normal(c);
  t.that(a == b, "the same seed and stream give the same numbers");
  t.that(a != c, "another stream gives other numbers");
  Rng(8, 3).normal(c);
  t.that(a != c, "another seed gives other numbers");

  Rng rng(2026);
  Values z(n);
  rng.uniform(z);
  double sum = 0.0, lo = 1.0, hi = 0.0;
  for (const double u : z) sum += u, lo = std::min(lo, u), hi = std::max(hi, u);
  t.that(lo >= 0.0 && hi < 1.0, "uniform draws are in [0, 1)");
  t.near(sum / n, 0.5, 5.0 * std::sqrt(1.0 / 12.0 / n), "uniform mean");

  rng.normal(z);
  double m1 = 0.0, m2 = 0.0, m4 = 0.0;
  for (const double v : z) m1 += v, m2 += v * v, m4 += v * v * v * v;
  t.near(m1 / n, 0.0, 5.0 / std::sqrt(n), "normal mean");
  t.near(m2 / n, 1.0, 5.0 * std::sqrt(2.0 / n), "normal variance");
  t.near(m4 / n, 3.0, 5.0 * std::sqrt(96.0 / n), "normal fourth moment");
  for (const double x : {-3.7, -3.0, -2.0, -1.0, -0.3, 0.0, 0.5, 1.5, 2.5, 3.5, 3.8}) {  // both sides of the ziggurat's tail at 3.65
    std::size_t below = 0;
    for (const double v : z) below += v < x;
    const double p = normal_cdf(x);
    t.near(static_cast<double>(below) / n, p, 5.0 * std::sqrt(p * (1.0 - p) / n), std::format("normal cdf at {}", x));
  }

  for (const double dof : {0.8, 2.5, 3.5, 10.0}) {  // 0.8: the gamma sampler's shape < 1 branch
    Values chi(n / 2);
    rng.chi_square(dof, chi);
    double c1 = 0.0, c2 = 0.0;
    for (const double v : chi) c1 += v, c2 += (v - dof) * (v - dof);
    const double count = static_cast<double>(chi.size());
    t.near(c1 / count, dof, 5.0 * std::sqrt(2.0 * dof / count), std::format("chi-square({}) mean", dof));
    // Var[(X - dof)^2] = 8 dof (dof + 6)
    t.near(c2 / count, 2.0 * dof, 5.0 * std::sqrt(8.0 * dof * (dof + 6.0) / count), std::format("chi-square({}) variance", dof));
  }
}

void test_t_sampler(Check& t, const Reference& ref) {
  // nu = 6: the covariance of t_nu(mean, S) is S nu / (nu - 2); tolerances as in the Python test.
  const std::size_t p = 3, n = 400'000;
  const Vector mean = as_vector(ref.at("t_a.mean"));
  const Matrix scale = as_matrix(ref.at("t_a.scale"), p, p);
  const StudentT q(6.0, mean, scale);
  Rng rng(1);
  Matrix x(n, p);
  q.sample(rng, x);
  const Vector m = x.colwise().mean();
  const Matrix centred = x.rowwise() - m.transpose();
  const Matrix cov = centred.transpose() * centred / static_cast<double>(n - 1);
  for (std::size_t a = 0; a < p; ++a) {
    t.near(m[a], mean[a], 0.02, "t sample mean");
    for (std::size_t b = 0; b < p; ++b)
      t.that(std::abs(cov(a, b) - 1.5 * scale(a, b)) < 0.02 + 0.05 * std::abs(1.5 * scale(a, b)), "t sample covariance");
  }
}

// ---- exact: the estimators replaying the Python random stream ----------------------------------

Model build_model(const Case& c) {
  const auto number = [&](std::size_t i) { return std::stod(c.model.at(i)); };
  if (c.model.at(0) == "linear")  // linear <dim> <d> <k> <noise> <n_theta>
    return LinearGaussian(std::stoul(c.model.at(1)), number(2), number(3), number(4), std::stoul(c.model.at(5))).model();
  Values design;  // mossbauer <poi> <noise> <n> <d...>
  for (std::size_t i = 4; i < c.model.size(); ++i) design.push_back(number(i));
  return mossbauer(design, c.model.at(1), number(2));
}

// The same model in other units, x' = scale * x. (With a power of two as the scale, the samples
// drawn from a recorded stream are the scaled samples exactly.)
Model in_other_units(const Model& m, double scale) {
  return Model(m.name, scale * m.prior_mean, scale * m.prior_sd, m.n_theta, m.n_obs, m.noise_sd,
               [forward = m.forward, scale](const ConstMatrixRef& x, MatrixRef g) { forward(x / scale, g); });
}

// Runs a case from its recorded stream; with `scale`, in parameters measured in other units.
Estimate replay(const Case& c, const Reference& ref, std::size_t cache_mb, bool& consumed, double scale = 1.0) {
  const Model model = scale == 1.0 ? build_model(c) : in_other_units(build_model(c), scale);
  const Target target = c.run.at(1) == "focused" ? Target::focused : Target::joint;
  const Sizes size{std::stoul(c.run.at(2)), std::stoul(c.run.at(3)), std::stoul(c.run.at(4))};
  Options options = named_options(c.options.at(0));
  for (std::size_t i = 1; i < c.options.size(); ++i)
    set_option(options, c.options[i].substr(0, c.options[i].find('=')), c.options[i].substr(c.options[i].find('=') + 1));
  options.cache_mb = cache_mb;
  options.nugget *= scale * scale;  // the nuggets are variances of the parameters
  options.nugget_cond *= scale * scale;
  Tape tape(ref.tapes.at(c.tape));
  Estimate est = c.run.at(0) == "prior" ? nested_mc(model, size, target, tape) : layered_mis(model, size, target, options, tape);
  consumed = tape.exhausted();
  return est;
}

void test_replay(Check& t, const Reference& ref) {
  int cases = 0;
  double worst = 0.0;
  for (const Case& c : ref.cases) {
    ++cases;
    bool consumed = false;
    if (c.expect.contains("support_error")) {  // Python refused (singular scale matrix): so must we
      t.throws<SupportError>([&] { replay(c, ref, 1024, consumed); }, c.name + ": support condition");
      continue;
    }
    const double tol = 1e-9;  // of the value, or absolute below one
    Estimate est;
    try {
      est = replay(c, ref, 1024, consumed);
    } catch (const std::exception& e) {
      t.that(false, std::format("{}: {}", c.name, e.what()));
      continue;
    }
    t.that(consumed, c.name + ": the whole stream was consumed");
    const auto expect = [&](const char* what, std::span<const double> got) {
      if (c.expect.contains(what)) t.near(got, c.expect.at(what), tol, std::format("{}: {}", c.name, what));
    };
    expect("eig", {&est.eig, 1});
    expect("log_ml", est.log_ml);
    expect("log_cl", est.log_cl);
    expect("cess_ml", est.cess_ml);
    expect("cess_cl", est.cess_cl);
    expect("ess", est.ess);
    expect("mu", flat_copy(est.mu));
    expect("components", Values(est.components.begin(), est.components.end()));
    worst = std::max(worst, std::abs(est.eig - c.expect.at("eig")[0]));
    if (c.run.at(0) == "lmis") {  // the density cache changes the speed, never a bit of the result
      const Estimate uncached = replay(c, ref, 0, consumed);
      t.that(uncached.eig == est.eig && uncached.log_ml == est.log_ml && uncached.log_cl == est.log_cl,
             c.name + ": identical without the density cache");
    }
  }
  std::cout << std::format("  {} cases; largest |EIG - Python| = {:.2e}\n", cases, worst);
  t.that(cases > 0, "the reference file has replay cases");
}

// Scaling the parameters by 2^270 or 2^-270 multiplies joint densities in four dimensions
// by 2^-1080 or 2^1080, respectively. This exercises the log-domain fallback when layer 1
// reuses proposals. Compare with the original Python values within tolerance. Skip the
// jitter case because its minimum diagonal shift does not scale with the parameters.
void test_replay_in_other_units(Check& t, const Reference& ref) {
  int cases = 0;
  double worst = 0.0;
  for (const Case& c : ref.cases) {
    const bool jitter = std::find(c.options.begin(), c.options.end(), "singular=jitter") != c.options.end();
    if (c.run.at(0) != "lmis" || c.expect.contains("support_error") || jitter) continue;
    ++cases;
    for (const double scale : {0x1p270, 0x1p-270}) {
      const std::string name = std::format("{} with parameters times 2^{}", c.name, std::log2(scale));
      bool consumed = false;
      Estimate est;
      try {
        est = replay(c, ref, 1024, consumed, scale);
      } catch (const std::exception& e) {
        t.that(false, std::format("{}: {}", name, e.what()));
        continue;
      }
      t.that(consumed, name + ": the whole stream was consumed");
      const auto expect = [&](const char* what, std::span<const double> got) {
        if (c.expect.contains(what)) t.near(got, c.expect.at(what), 1e-9, std::format("{}: {}", name, what));
      };
      expect("eig", {&est.eig, 1});
      expect("log_ml", est.log_ml);
      expect("log_cl", est.log_cl);
      expect("cess_ml", est.cess_ml);
      expect("cess_cl", est.cess_cl);
      expect("ess", est.ess);
      expect("mu", flat_copy(est.mu / scale));
      expect("components", Values(est.components.begin(), est.components.end()));
      worst = std::max(worst, std::abs(est.eig - c.expect.at("eig")[0]));
    }
  }
  std::cout << std::format("  {} cases, each in two units; largest |EIG - Python| = {:.2e}\n", cases, worst);
  t.that(cases > 0, "the reference file has replay cases for layered sampling");

  // High dimension does the same to the densities: the standard normal prior density of a point
  // in 560 dimensions is about e^-800. (The estimates themselves mean little with two samples.)
  const auto run = [&](std::size_t dim, const Options& options, const char* what) {
    try {
      Rng rng(1);
      const Estimate est = layered_mis(LinearGaussian(dim, 0.8).model(), {2, 2, 2}, Target::focused, options, rng);
      t.that(std::isfinite(est.eig), std::format("{}: a finite estimate", what));
      return est.components;
    } catch (const std::exception& e) {
      t.that(false, std::format("{}: {}", what, e.what()));
      return std::vector<int>{};
    }
  };
  run(560, {}, "560 dimensions, as printed");
  Options all;
  all.prune = Prune::all;
  t.that(run(180, all, "180 dimensions, prune=all") == std::vector<int>{0, 1}, "180 dimensions: the second sample reuses the first distribution");
}

// ---- statistical: against closed forms and the Mossbauer reference -----------------------------

struct Stats {
  double mean, sd, se;
};
Stats stats(const Values& v) {
  const double n = static_cast<double>(v.size());
  double sum = 0.0, ss = 0.0;
  for (const double x : v) sum += x;
  for (const double x : v) ss += (x - sum / n) * (x - sum / n);
  const double sd = std::sqrt(ss / (n - 1.0));
  return {sum / n, sd, sd / std::sqrt(n)};
}

// Replicates of an LMIS estimate of the linear-Gaussian model, each paired with the estimate that
// uses exact inner quantities on the same outer samples: the mean difference is the bias of the
// inner estimators with the outer-loop noise removed.
struct Paired {
  Values eig, diff;
};
Paired paired_lmis(const LinearGaussian& lg, Sizes size, Target target, const Options& options, std::size_t reps,
                   std::uint64_t seed) {
  const Model model = lg.model();
  const auto runs = run_replicates(reps, seed, 1, [&](Rng& rng) {
    const Estimate est = layered_mis(model, size, target, options, rng);
    return std::pair{est.eig, est.eig - exact_inner_eig(lg, est, target)};
  });
  Paired out;
  for (const auto& [eig, diff] : runs) out.eig.push_back(eig), out.diff.push_back(diff);
  return out;
}

// LMIS converges to the closed form. The allowance `bias_tol` is for the bias the estimator
// truly has at the given budget (measured with the Python in ../python); on top of it come three (paired) or four standard errors of the replicate mean.
void check_closed_form(Check& t, const char* label, const LinearGaussian& lg, Sizes size, Target target, std::size_t reps,
                       std::uint64_t seed, double bias_tol) {
  const double exact = target == Target::focused ? lg.eig_focused() : lg.eig_joint();
  const Paired r = paired_lmis(lg, size, target, {}, reps, seed);
  const Stats eig = stats(r.eig), bias = stats(r.diff);
  std::cout << std::format("  {}: exact {:.4f}, mean {:.4f} +- {:.4f}; paired bias {:+.4f} +- {:.4f} (allowed {})\n", label, exact,
                           eig.mean, eig.se, bias.mean, bias.se, bias_tol);
  t.that(std::abs(bias.mean) < bias_tol + 3.0 * bias.se, std::format("{}: paired bias", label));
  t.that(std::abs(eig.mean - exact) < bias_tol + 4.0 * eig.se, std::format("{}: mean against the closed form", label));
}

void test_lmis_closed_forms(Check& t, const Reference&) {
  const LinearGaussian lg4(4, 0.8), lg8(8, 0.8);
  check_closed_form(t, "4-D focused, N=1000 M=100", lg4, {1000, 100, 100}, Target::focused, 12, 3, 0.012);
  check_closed_form(t, "4-D joint,   N=1000 M=100", lg4, {1000, 100, 100}, Target::joint, 12, 3, 0.03);
  // The allocation of Fig. 7 at about 1e5 model evaluations. The 8-D bias is real (about 0.04
  // to 0.065): the recycled samples miss the posterior for outer samples deep in the prior tail.
  check_closed_form(t, "4-D focused, N=2211 M=22 ", lg4, {2211, 22, 22}, Target::focused, 16, 1, 0.015);
  check_closed_form(t, "8-D focused, N=2211 M=22 ", lg8, {2211, 22, 22}, Target::focused, 16, 1, 0.09);

  // The bias falls with the budget (same ratio N = 100 M as above).
  const Stats small = stats(paired_lmis(lg4, {373, 3, 3}, Target::focused, {}, 24, 373).diff);
  const Stats large = stats(paired_lmis(lg4, {1232, 12, 12}, Target::focused, {}, 24, 1232).diff);
  std::cout << std::format("  4-D paired bias: {:+.4f} at N=373 M=3, {:+.4f} at N=1232 M=12\n", small.mean, large.mean);
  t.that(small.mean > 3.0 * large.mean && large.mean > 0.0, "the LMIS bias falls with the budget");
}

void test_prior_sampling(Check& t, const Reference&) {
  // A wide likelihood (weakly informative design), so that prior sampling is accurate: every
  // inner estimate must then be close to the closed form (M = 20000 samples each).
  for (const std::size_t n : {4, 8}) {
    const LinearGaussian lg(n, 0.5, 1.0, 2.0);
    Rng rng(4, n);
    const Estimate est = nested_mc(lg.model(), {400, 20000, 20000}, Target::focused, rng);
    Values d_ml, d_cl;
    for (std::size_t i = 0; i < 400; ++i) {
      d_ml.push_back(est.log_ml[i] - lg.log_marginal(row(est.y, i)));
      d_cl.push_back(est.log_cl[i] - lg.log_conditional(row(est.y, i), row(est.x, i).first(1)));
    }
    for (const auto* d : {&d_ml, &d_cl}) {
      double abs_mean = 0.0, abs_max = 0.0;
      for (const double v : *d) abs_mean += std::abs(v) / 400.0, abs_max = std::max(abs_max, std::abs(v));
      t.that(abs_mean < 0.03 && std::abs(stats(*d).mean) < 0.003 && abs_max < 0.4,
             std::format("{}-D prior sampling: inner estimates (mean |error| {:.4f}, mean error {:+.5f}, max {:.3f})", n,
                         abs_mean, stats(*d).mean, abs_max));
    }
    t.that(est.model_evals == 400 * 40001, "evaluation count");
  }
  // Fig. 8: the bias of prior sampling is positive and halves when M doubles (4-D, d = 0.8).
  const LinearGaussian lg(4, 0.8);
  const Model model = lg.model();
  Values bias;
  for (const std::size_t m : {400, 800}) {
    const auto eig = run_replicates(400, m, 1, [&](Rng& rng) { return nested_mc(model, {100, m, m}, Target::focused, rng).eig; });
    bias.push_back(stats(eig).mean - lg.eig_focused());
  }
  std::cout << std::format("  prior sampling, 4-D, N=100: bias {:+.4f} at M=400, {:+.4f} at M=800 (ratio {:.2f})\n", bias[0], bias[1],
                           bias[0] / bias[1]);
  t.that(bias[0] > 0.0 && bias[1] > 0.0 && bias[0] / bias[1] > 1.5 && bias[0] / bias[1] < 2.6, "prior-sampling bias scales like 1 / M");
}

void test_mossbauer_reference(Check& t, const Reference&) {
  // Focused EIG of 'center' at d = (-1.3, 0, 1.3), sigma = 0.1: 1.5381 +- 0.0008 by quadrature
  // (computed with ../python/lmis/mossbauer_quad.py). LMIS as printed at N = 1000, M = 100 has a bias of a
  // few thousandths (allowance 0.005) and a standard deviation of about 0.03 per estimate, so
  // 24 replicates resolve 0.006; the test allows four standard errors of the difference.
  const Values design = {-1.3, 0.0, 1.3};
  const Model model = mossbauer(design, "center");
  const double reference = 1.5381, reference_se = 0.0008;
  const auto eig = run_replicates(24, 11, 1, [&](Rng& rng) { return layered_mis(model, {1000, 100, 100}, Target::focused, {}, rng).eig; });
  const Stats s = stats(eig);
  std::cout << std::format("  Mossbauer: LMIS {:.4f} +- {:.4f} (sd {:.3f}), reference {} +- {}\n", s.mean, s.se, s.sd, reference, reference_se);
  t.that(std::abs(s.mean - reference) < 0.005 + 4.0 * std::hypot(s.se, reference_se), "Mossbauer EIG against the quadrature reference");
  t.that(s.sd > 0.015 && s.sd < 0.06, "spread of the Mossbauer estimates");

  // Both quirks act only on the biasing distributions: same outer samples, fewer reused
  // components (the test against p(x_m) is stricter), same target.
  Rng a(6), b(6);
  const Estimate printed = layered_mis(model, {600, 60, 60}, Target::focused, {}, a);
  const Estimate quirks = layered_mis(model, {600, 60, 60}, Target::focused, named_options("quirks"), b);
  const auto mean_components = [](const Estimate& e) {
    double sum = 0.0;
    for (const int k : e.components) sum += k;
    return sum / static_cast<double>(e.components.size());
  };
  t.that(printed.y == quirks.y, "option sets see the same outer samples");
  t.that(mean_components(quirks) < mean_components(printed), "the quirks reuse fewer components");
  t.that(std::abs(printed.eig - quirks.eig) < 0.08, "the quirks do not change the target");
}

void test_switches(Check& t, const Reference&) {
  // Without a nugget the support condition fails: with tiny noise all the weight sits on one
  // prior sample, the covariance estimate is singular and a t with that scale has no density.
  const Model sharp = LinearGaussian(4, 0.8, 5.0, 1e-3).model();
  Options no_nugget;
  no_nugget.nugget = 0.0;
  Options floored = no_nugget;
  floored.singular = Singular::jitter;
  const auto run = [&](const Options& o) {
    Rng rng(0);
    return layered_mis(sharp, {40, 5, 5}, Target::focused, o, rng);
  };
  t.throws<SupportError>([&] { run(no_nugget); }, "no nugget: SupportError");
  t.that(std::isfinite(run({}).eig), "with the nugget the same run goes through");
  bool finite = true;
  for (const double v : run(floored).log_ml) finite = finite && std::isfinite(v);
  t.that(finite, "with the numerical floor too");

  // A defensive component bounds the weights by 1 / delta, hence both inner estimates by
  // max likelihood / delta.
  const Model model = LinearGaussian(4, 0.8).model();
  Options defensive;
  defensive.defensive = 0.2;
  Rng rng(5);
  const Estimate est = layered_mis(model, {200, 20, 20}, Target::focused, defensive, rng);
  const double bound = -4.0 * (0.5 * log_2pi + std::log(0.4)) - std::log(0.2) + 1e-9;
  bool bounded = std::isfinite(est.eig);
  for (std::size_t i = 0; i < 200; ++i) bounded = bounded && est.log_ml[i] <= bound && est.log_cl[i] <= bound;
  t.that(bounded, "defensive component: bounded inner estimates");
  t.that(est.model_evals == 200 * 41, "evaluation count");
  Options invalid;
  invalid.defensive = 1.0;
  t.throws<std::invalid_argument>([&] { layered_mis(model, {10, 2, 2}, Target::focused, invalid, rng); }, "delta = 1 is refused");

  // A model added in a few lines, whose forward map fails (NaN) far from the prior mass. The
  // heavy-tailed proposals do reach that region: those samples get likelihood zero and are
  // counted, and the estimate stays finite.
  const Model fragile("fragile", Vector::Zero(2), Vector::Ones(2), 1, 1, 0.5, [](const ConstMatrixRef& x, MatrixRef g) {
    for (Eigen::Index r = 0; r < x.rows(); ++r)
      g(r, 0) = std::abs(x(r, 0)) > 5.0 ? std::nan("") : x(r, 0) + 0.5 * x(r, 1) * x(r, 1);
  });
  Rng rng2(2);
  const Estimate rough = layered_mis(fragile, {300, 30, 30}, Target::focused, {}, rng2);
  bool all_finite = std::isfinite(rough.eig);
  for (std::size_t i = 0; i < 300; ++i) all_finite = all_finite && std::isfinite(rough.log_ml[i]) && std::isfinite(rough.log_cl[i]);
  std::cout << std::format("  model with a failing forward map: {} of {} inner samples had likelihood zero, EIG {:.3f}\n",
                           rough.zero_likelihood, 300 * 60, rough.eig);
  t.that(rough.zero_likelihood > 0 && all_finite, "non-finite model output: counted, and the estimate is finite");
  Rng rng3(2);
  t.that(nested_mc(fragile, {50, 200, 200}, Target::focused, rng3).zero_likelihood == 0, "prior samples do not reach the failing region");
}

// The example of README.md, "Adding a model": y_j = a exp(-b t_j) + noise, a ~ N(1, 0.5^2) of
// interest, log b ~ N(0, 0.3^2) a nuisance parameter.
Model decay(std::vector<double> times, double noise_sd) {
  Vector mean(2), sd(2);
  mean << 1.0, 0.0;
  sd << 0.5, 0.3;
  const std::size_t n_obs = times.size();
  return Model("decay", mean, sd, /* n_theta = */ 1, n_obs, noise_sd,
               [t = std::move(times)](const ConstMatrixRef& x, MatrixRef g) {
                 for (Eigen::Index r = 0; r < x.rows(); ++r)
                   for (std::size_t j = 0; j < t.size(); ++j) g(r, j) = x(r, 0) * std::exp(-std::exp(x(r, 1)) * t[j]);
               });
}

void test_user_model(Check& t, const Reference&) {
  // No closed form: the three estimators must agree with each other. Prior sampling with
  // M = 4000 is nearly unbiased here (the posterior is not much narrower than the prior).
  const Model model = decay({0.5, 1.0, 2.0}, 0.2);
  const auto lmis_runs = run_replicates(16, 21, 1, [&](Rng& rng) { return layered_mis(model, {400, 40, 40}, Target::focused, {}, rng).eig; });
  const auto is_runs = run_replicates(16, 22, 1, [&](Rng& rng) {
    return layered_mis(model, {400, 40, 40}, Target::focused, named_options("single_is"), rng).eig;
  });
  const auto prior_runs = run_replicates(16, 23, 1, [&](Rng& rng) { return nested_mc(model, {400, 4000, 4000}, Target::focused, rng).eig; });
  const Stats a = stats(lmis_runs), b = stats(is_runs), c = stats(prior_runs);
  std::cout << std::format("  decay model: LMIS {:.4f} +- {:.4f}, single IS {:.4f} +- {:.4f}, prior sampling {:.4f} +- {:.4f}\n", a.mean, a.se,
                           b.mean, b.se, c.mean, c.se);
  t.that(std::abs(a.mean - c.mean) < 0.01 + 4.0 * std::hypot(a.se, c.se), "LMIS agrees with prior sampling");
  t.that(std::abs(b.mean - c.mean) < 0.02 + 4.0 * std::hypot(b.se, c.se), "single importance sampling agrees with prior sampling");
}

void test_threads_and_cache(Check& t, const Reference&) {
  // Replicate r draws from its own stream, so the results cannot depend on the thread count.
  const Model model = LinearGaussian(4, 0.8).model();
  const auto run = [&](std::uint64_t seed, unsigned threads) {
    return run_replicates(8, seed, threads, [&](Rng& rng) { return layered_mis(model, {150, 15, 15}, Target::focused, {}, rng).log_ml; });
  };
  const auto one = run(123, 1);
  t.that(one == run(123, 2), "bit-identical results with one and two threads");
  t.that(one != run(124, 2), "another seed gives other results");
  t.that(one[0] != one[1], "replicates differ");

  // The memory budget of the density cache changes the run time only.
  Values eig;
  for (const std::size_t megabytes : {1024, 1, 0}) {
    Options o;
    o.cache_mb = megabytes;
    Rng rng(9);
    eig.push_back(layered_mis(model, {300, 30, 30}, Target::focused, o, rng).eig);
  }
  t.that(eig[0] == eig[1] && eig[0] == eig[2], "the cache budget does not change the estimate");
}

}  // namespace

int main(int argc, char** argv) {
  struct Test {
    const char* group;
    const char* name;
    std::function<void(Check&, const Reference&)> run;
  };
  const std::vector<Test> tests = {
      {"unit", "the comparison used by these tests", test_comparison},
      {"unit", "log-sum-exp and effective sample size", test_log_sums},
      {"unit", "multivariate t: density, kernel, support condition", test_t_distribution},
      {"unit", "weighted moments", test_moments},
      {"unit", "Gaussian conditional", test_gaussian_conditional},
      {"unit", "linear-Gaussian model and closed forms", test_linear_gaussian},
      {"unit", "Mossbauer model", test_mossbauer},
      {"unit", "option sets", test_options},
      {"unit", "sample sizes too large for the address space", test_size_limits},
      {"unit", "non-finite settings and estimates", test_non_finite},
      {"unit", "results of replicates computed on several threads", test_replicate_results},
      {"unit", "generator: uniform, normal, chi-square", test_generator},
      {"unit", "multivariate t sampler", test_t_sampler},
      {"exact", "estimators replaying the Python random stream", test_replay},
      {"exact", "the same streams with densities outside the range of a double", test_replay_in_other_units},
      {"statistical", "LMIS against the linear-Gaussian closed forms", test_lmis_closed_forms},
      {"statistical", "prior sampling against the closed forms", test_prior_sampling},
      {"statistical", "Mossbauer reference value; quirks", test_mossbauer_reference},
      {"statistical", "nugget, numerical floor, defensive component", test_switches},
      {"statistical", "a user-defined model: the three estimators agree", test_user_model},
      {"statistical", "thread count and cache budget", test_threads_and_cache},
  };
  if (argc < 2) {
    std::cerr << "usage: tests <data-dir> [unit|exact|statistical]\n";
    return 2;
  }
  const std::string group = argc > 2 ? argv[2] : "";
  int failed = 0, checks = 0;
  try {
    const Reference ref = load_reference(std::string(argv[1]) + "/reference.txt");
    for (const Test& test : tests) {
      if (!group.empty() && group != test.group) continue;
      std::cout << std::format("[{}] {}\n", test.group, test.name) << std::flush;
      Check check;
      try {
        test.run(check, ref);
      } catch (const std::exception& e) {
        check.that(false, std::format("unexpected exception: {}", e.what()));
      }
      failed += check.failed;
      checks += check.count;
    }
  } catch (const std::exception& e) {
    std::cerr << "tests: " << e.what() << "\n";
    return 2;
  }
  std::cout << std::format("{} checks, {} failed\n", checks, failed);
  if (checks == 0) std::cerr << "tests: no test in group '" << group << "'\n";
  return failed == 0 && checks > 0 ? 0 : 1;
}
