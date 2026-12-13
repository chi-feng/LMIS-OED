// lmis-eig: replicated estimates of the expected information gain from the command line.
#include "lmis/estimators.hpp"
#include "lmis/models.hpp"
#include "lmis/parallel.hpp"

#include <charconv>
#include <chrono>
#include <cmath>
#include <concepts>
#include <format>
#include <iostream>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace lmis;

constexpr double nan = std::numeric_limits<double>::quiet_NaN();

constexpr std::string_view usage = R"(usage: lmis-eig [flags]

model
  --model linear|mossbauer   linear-Gaussian example (default) or the Mossbauer model
  --design d[,d...]          linear: the scalar d (default 0.8); mossbauer: velocities (default -1.3,0,1.3)
  --dim n  --k k  --n-theta n   linear only: dimension (4), scale k (5), parameters of interest (1)
  --poi name                 mossbauer only: center (default), width, height or offset
  --noise sd                 noise standard deviation (linear 0.4, mossbauer 0.1)
estimator
  --method lmis|is|prior     layered multiple importance sampling (default), single importance
                             sampling (lmis without reuse), or prior sampling
  --target focused|joint     EIG in the parameters of interest (default) or in all parameters
  --N n  --M m  [--M1 m --M2 m]   outer and inner sample sizes (1000, 100)
  --options name             option set of lmis: printed (default), quirk_2a, quirk_2b, quirks,
                             ancestor_2015, printed_nocap, quirks_nocap, single_is
  --set key=value            change one switch (repeatable), e.g. --set nugget=1e-2
run
  --reps r  --seed s  --threads t   replicates (1), master seed (1), worker threads (1)
  --format json|csv          output format (json)
)";

struct Config {
  std::string model = "linear", poi = "center", method = "lmis", options_name = "printed", format = "json";
  std::optional<std::vector<double>> design;
  std::size_t dim = 4, n_theta = 1;
  double k = 5.0;
  std::optional<double> noise;
  Target target = Target::focused;
  Options options;
  Sizes size{1000, 100, 100};
  std::size_t reps = 1;
  std::uint64_t seed = 1;
  unsigned threads = 1;
};

// A finite number: no flag has a use for "inf" or "nan", which std::stod reads.
double to_number(const std::string& flag, const std::string& text) {
  std::size_t used = 0;
  double value = 0.0;
  try {
    value = std::stod(text, &used);
  } catch (const std::exception&) {
  }
  if (used != text.size() || text.empty() || !std::isfinite(value))
    throw std::invalid_argument(std::format("{}: bad number '{}'", flag, text));
  return value;
}

// A non-negative integer, read as an integer of the type it is stored in. (Read as a double, two
// seeds above 2^53 would become one, and converting a value beyond the type's range is undefined.)
template <std::unsigned_integral Count>
Count to_count(const std::string& flag, const std::string& text) {
  Count value{};
  const char* const end = text.data() + text.size();
  const auto [stop, error] = std::from_chars(text.data(), end, value);
  if (error != std::errc{} || stop != end) throw std::invalid_argument(std::format("{}: bad count '{}'", flag, text));
  return value;
}

Config parse(int argc, char** argv) {
  Config c;
  std::vector<std::pair<std::string, std::string>> settings;  // --set, applied after --options
  std::set<std::string> seen;
  for (int a = 1; a < argc; ++a) {
    const std::string flag = argv[a];
    if (flag != "--set" && !seen.insert(flag).second) throw std::invalid_argument(std::format("{} given twice", flag));
    if (flag == "--help" || flag == "-h") {
      std::cout << usage;
      std::exit(0);
    }
    if (a + 1 >= argc) throw std::invalid_argument(std::format("{}: missing value", flag));
    const std::string value = argv[++a];
    if (flag == "--model") c.model = value;
    else if (flag == "--design") {
      c.design.emplace();
      std::istringstream parts(value);
      for (std::string part; std::getline(parts, part, ',');) c.design->push_back(to_number(flag, part));
    } else if (flag == "--dim") c.dim = to_count<std::size_t>(flag, value);
    else if (flag == "--k") c.k = to_number(flag, value);
    else if (flag == "--n-theta") c.n_theta = to_count<std::size_t>(flag, value);
    else if (flag == "--poi") c.poi = value;
    else if (flag == "--noise") c.noise = to_number(flag, value);
    else if (flag == "--method") c.method = value;
    else if (flag == "--target") {
      if (value != "focused" && value != "joint") throw std::invalid_argument("--target: focused or joint");
      c.target = value == "focused" ? Target::focused : Target::joint;
    } else if (flag == "--N" || flag == "-N") c.size.n = to_count<std::size_t>(flag, value);
    else if (flag == "--M" || flag == "-M") c.size.m1 = c.size.m2 = to_count<std::size_t>(flag, value);
    else if (flag == "--M1") c.size.m1 = to_count<std::size_t>(flag, value);
    else if (flag == "--M2") c.size.m2 = to_count<std::size_t>(flag, value);
    else if (flag == "--options") c.options_name = value;
    else if (flag == "--set") {
      const auto eq = value.find('=');
      if (eq == std::string::npos) throw std::invalid_argument("--set: expected key=value");
      settings.emplace_back(value.substr(0, eq), value.substr(eq + 1));
    } else if (flag == "--reps") c.reps = to_count<std::size_t>(flag, value);
    else if (flag == "--seed") c.seed = to_count<std::uint64_t>(flag, value);
    else if (flag == "--threads") c.threads = to_count<unsigned>(flag, value);
    else if (flag == "--format") c.format = value;
    else throw std::invalid_argument(std::format("unknown flag {}", flag));
  }
  if (c.method != "lmis" && c.method != "is" && c.method != "prior") throw std::invalid_argument("--method: lmis, is or prior");
  if (c.format != "json" && c.format != "csv") throw std::invalid_argument("--format: json or csv");
  if (c.size.n < 1 || c.size.m1 < 1 || c.size.m2 < 1 || c.reps < 1 || c.threads < 1)
    throw std::invalid_argument("sample sizes, replicates and threads must be at least 1");
  c.options = named_options(c.options_name);
  if (c.method == "is") c.options.prune = Prune::none;
  for (const auto& [key, value] : settings) set_option(c.options, key, value);
  if (c.method == "is" && c.options.prune != Prune::none)
    throw std::invalid_argument("--method is: single importance sampling reuses nothing, so prune must be none");
  validate(c.options);
  return c;
}

// What one replicate reports: the estimate and the means of its per-sample diagnostics.
struct Replicate {
  double eig = nan, exact_inner = nan, components = nan, ess = nan, cess_ml = nan, cess_cl = nan, seconds = 0.0;
  std::size_t zero_likelihood = 0;
  double cache_mb = 0.0;  // memory used by the density cache
  std::string error;
};

// Everything the two output formats print.
struct Report {
  std::string model, design, target, method, options;
  Sizes size{};
  std::size_t model_evals = 0, failed = 0;
  std::uint64_t seed = 0;
  unsigned threads = 1;
  std::vector<Replicate> replicates;
  double exact = nan;  // closed form (linear-Gaussian model)
  double mean = nan, sd = nan, se = nan, bias_paired = nan, bias_paired_se = nan, seconds = nan;
};

template <class Range>
double mean_of(const Range& values) {
  double sum = 0.0;
  for (const auto v : values) sum += static_cast<double>(v);
  return values.empty() ? nan : sum / static_cast<double>(values.size());
}

double sd_of(const std::vector<double>& values) {
  const double m = mean_of(values);
  double ss = 0.0;
  for (const double v : values) ss += (v - m) * (v - m);
  return values.size() > 1 ? std::sqrt(ss / static_cast<double>(values.size() - 1)) : nan;
}

Report run(const Config& c) {
  // The model, and for the linear-Gaussian example its closed forms.
  std::optional<LinearGaussian> linear;
  std::vector<double> design;
  if (c.model == "linear") {
    design = c.design.value_or(std::vector<double>{0.8});
    if (design.size() != 1) throw std::invalid_argument("--design: the linear model has a scalar design");
    linear.emplace(c.dim, design[0], c.k, c.noise.value_or(0.4), c.n_theta);
  } else if (c.model == "mossbauer") {
    design = c.design.value_or(std::vector<double>{-1.3, 0.0, 1.3});
  } else {
    throw std::invalid_argument("--model: linear or mossbauer");
  }
  const Model model = linear ? linear->model() : mossbauer(design, c.poi, c.noise.value_or(0.1));
  const bool focused = c.target == Target::focused;

  Report r;
  r.model = model.name;
  for (const double d : design) r.design += std::format("{}{}", r.design.empty() ? "" : ", ", d);
  r.target = focused ? "focused" : "joint";
  r.method = c.method;
  r.options = c.method == "prior" ? "" : to_string(c.options);
  r.size = c.size;
  // As the estimators count: the conditional likelihood takes M2 evaluations per outer sample
  // only where it is estimated, which needs nuisance parameters.
  const bool conditional = focused && model.n_theta < model.dim();
  r.model_evals = c.size.n * (1 + c.size.m1 + (conditional ? c.size.m2 : 0));
  r.seed = c.seed;
  r.threads = c.threads;
  if (linear) r.exact = focused ? linear->eig_focused() : linear->eig_joint();

  r.replicates = run_replicates(c.reps, c.seed, c.threads, [&](Rng& rng) {
    Replicate out;
    const auto start = std::chrono::steady_clock::now();
    try {
      const Estimate est = c.method == "prior" ? nested_mc(model, c.size, c.target, rng)
                                               : layered_mis(model, c.size, c.target, c.options, rng);
      out.eig = est.eig;
      out.components = mean_of(est.components);
      out.ess = mean_of(est.ess);
      out.cess_ml = mean_of(est.cess_ml);
      out.cess_cl = mean_of(est.cess_cl);
      out.zero_likelihood = est.zero_likelihood;
      out.cache_mb = static_cast<double>(est.cache_bytes) / 1048576.0;
      // The same outer samples with exact inner quantities: the difference is the bias of the
      // inner estimators without the outer-loop noise.
      if (linear) out.exact_inner = exact_inner_eig(*linear, est, c.target);
    } catch (const SupportError& e) {
      out.error = e.what();
    }
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return out;
  });

  // Summary over the replicates that succeeded.
  std::vector<double> eigs, paired, seconds;
  for (const Replicate& x : r.replicates) {
    seconds.push_back(x.seconds);
    if (!x.error.empty()) continue;
    eigs.push_back(x.eig);
    paired.push_back(x.eig - x.exact_inner);
  }
  const double root = std::sqrt(static_cast<double>(eigs.size()));
  r.failed = r.replicates.size() - eigs.size();
  r.mean = mean_of(eigs);
  r.sd = sd_of(eigs);
  r.se = r.sd / root;
  r.bias_paired = mean_of(paired);
  r.bias_paired_se = sd_of(paired) / root;
  r.seconds = mean_of(seconds);
  return r;
}

void write_csv(std::ostream& out, const Report& r) {
  out << "replicate,eig,exact_inner,components,ess,cess_ml,cess_cl,zero_likelihood,cache_mb,seconds,error\n";
  for (std::size_t i = 0; i < r.replicates.size(); ++i) {
    const Replicate& x = r.replicates[i];
    out << std::format("{},{},{},{},{},{},{},{},{:.1f},{:.4f},{}\n", i, x.eig, x.exact_inner, x.components, x.ess,
                       x.cess_ml, x.cess_cl, x.zero_likelihood, x.cache_mb, x.seconds, x.error);
  }
  out << std::format("# model={} design=[{}] target={} method={} N={} M1={} M2={} model_evals={} seed={}\n", r.model,
                     r.design, r.target, r.method, r.size.n, r.size.m1, r.size.m2, r.model_evals, r.seed);
  if (!r.options.empty()) out << "# options: " << r.options << "\n";
  out << std::format("# mean={} sd={} se={} exact={} bias={} bias_paired={} bias_paired_se={} failed={}\n", r.mean, r.sd,
                     r.se, r.exact, r.mean - r.exact, r.bias_paired, r.bias_paired_se, r.failed);
}

void write_json(std::ostream& out, const Report& r) {
  // JSON has no NaN: missing numbers are written as null.
  const auto num = [](double v) { return std::isfinite(v) ? std::format("{}", v) : std::string("null"); };
  out << std::format("{{\n  \"model\": \"{}\", \"design\": [{}], \"target\": \"{}\", \"method\": \"{}\",\n", r.model,
                     r.design, r.target, r.method);
  out << std::format("  \"N\": {}, \"M1\": {}, \"M2\": {}, \"model_evals\": {}, \"seed\": {}, \"threads\": {},\n", r.size.n,
                     r.size.m1, r.size.m2, r.model_evals, r.seed, r.threads);
  if (!r.options.empty()) out << std::format("  \"options\": \"{}\",\n", r.options);
  out << "  \"replicates\": [\n";
  for (std::size_t i = 0; i < r.replicates.size(); ++i) {
    const Replicate& x = r.replicates[i];
    out << std::format("    {{\"eig\": {}, \"exact_inner\": {}, \"components\": {}, \"ess\": {}, \"cess_ml\": {}, \"cess_cl\": {}, "
                       "\"zero_likelihood\": {}, \"cache_mb\": {:.1f}, \"seconds\": {:.4f}{}}}{}\n",
                       num(x.eig), num(x.exact_inner), num(x.components), num(x.ess), num(x.cess_ml), num(x.cess_cl),
                       x.zero_likelihood, x.cache_mb, x.seconds,
                       x.error.empty() ? "" : std::format(", \"error\": \"{}\"", x.error),
                       i + 1 < r.replicates.size() ? "," : "");
  }
  out << "  ],\n";
  out << std::format("  \"summary\": {{\"replicates\": {}, \"failed\": {}, \"mean\": {}, \"sd\": {}, \"se\": {}, \"exact\": {}, "
                     "\"bias\": {}, \"bias_paired\": {}, \"bias_paired_se\": {}, \"seconds_per_estimate\": {:.4f}}}\n}}\n",
                     r.replicates.size(), r.failed, num(r.mean), num(r.sd), num(r.se), num(r.exact), num(r.mean - r.exact),
                     num(r.bias_paired), num(r.bias_paired_se), r.seconds);
}

}  // namespace

int main(int argc, char** argv) {
  try {
    const Config config = parse(argc, argv);
    const Report report = run(config);
    config.format == "csv" ? write_csv(std::cout, report) : write_json(std::cout, report);
    return report.failed == report.replicates.size() ? 1 : 0;
  } catch (const std::exception& e) {
    std::cerr << "lmis-eig: " << e.what() << "\n(--help lists the flags)\n";
    return 2;
  }
}
