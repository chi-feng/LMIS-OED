// Named option sets and the text form of the switches (used by the command line and the tests).
#include "lmis/estimators.hpp"

#include <array>
#include <cmath>
#include <format>
#include <stdexcept>
#include <utility>

namespace lmis {
namespace {

template <class E>
using Names = std::span<const std::pair<std::string_view, E>>;

constexpr std::pair<std::string_view, Prune> prune_names[] = {
    {"paper", Prune::paper}, {"ancestor", Prune::ancestor}, {"all", Prune::all}, {"none", Prune::none}};
constexpr std::pair<std::string_view, Cond> cond_names[] = {
    {"gaussian", Cond::gaussian}, {"t", Cond::t}, {"marginal", Cond::marginal}};
constexpr std::pair<std::string_view, Singular> singular_names[] = {
    {"raise", Singular::raise}, {"jitter", Singular::jitter}};
constexpr std::pair<std::string_view, bool> bool_names[] = {
    {"true", true}, {"false", false}, {"1", true}, {"0", false}};

[[noreturn]] void bad(std::string_view key, std::string_view value) {
  throw std::invalid_argument(std::format("option {}: bad value '{}'", key, value));
}

template <class E>
E parse(Names<E> names, std::string_view key, std::string_view value) {
  for (const auto& [text, e] : names)
    if (text == value) return e;
  bad(key, value);
}

template <class E>
std::string_view name_of(Names<E> names, E value) {
  for (const auto& [text, e] : names)
    if (e == value) return text;
  return "?";
}

// A number; "none" stands for `none_value` (no cap, no cut-off).
double parse_number(std::string_view key, std::string_view value, double none_value = std::nan("")) {
  if (value == "none" && !std::isnan(none_value)) return none_value;
  try {
    std::size_t used = 0;
    const double number = std::stod(std::string(value), &used);
    if (used == value.size() && !std::isnan(number)) return number;
  } catch (const std::exception&) {
  }
  bad(key, value);
}

// The quirk sets reproduce the behaviour of ../src/ before its fixes of December 2026; they
// exist for comparison with results from that code.
constexpr std::pair<std::string_view, Options> named_sets[] = {
    {"printed", {}},
    {"quirk_2a", {.mixed_likelihood = true}},
    {"quirk_2b", {.prune = Prune::ancestor}},
    {"quirks", {.prune = Prune::ancestor, .mixed_likelihood = true}},
    {"ancestor_2015", {.nugget_cond = 1e-3, .prune = Prune::ancestor, .mixed_likelihood = true}},
    {"printed_nocap", {.max_components = Options::no_cap}},
    {"quirks_nocap", {.prune = Prune::ancestor, .max_components = Options::no_cap, .mixed_likelihood = true}},
    {"single_is", {.prune = Prune::none}},
};

}  // namespace

Options named_options(std::string_view name) {
  for (const auto& [text, options] : named_sets)
    if (text == name) return options;
  throw std::invalid_argument(std::format("unknown option set '{}'", name));
}

std::span<const std::string_view> option_set_names() {
  static constexpr auto names = [] {
    std::array<std::string_view, std::size(named_sets)> out;
    for (std::size_t i = 0; i < out.size(); ++i) out[i] = named_sets[i].first;
    return out;
  }();
  return names;
}

void set_option(Options& o, std::string_view key, std::string_view value) {
  if (key == "nu") o.nu = parse_number(key, value);
  else if (key == "nugget") o.nugget = parse_number(key, value);
  else if (key == "nugget_cond") o.nugget_cond = parse_number(key, value);
  else if (key == "singular") o.singular = parse<Singular>(singular_names, key, value);
  else if (key == "defensive") o.defensive = parse_number(key, value);
  else if (key == "sort") o.sort = parse<bool>(bool_names, key, value);
  else if (key == "prune") o.prune = parse<Prune>(prune_names, key, value);
  else if (key == "max_components") {
    const double cap = parse_number(key, value, Options::no_cap);
    if (cap < 1.0 || cap > Options::no_cap || cap != std::floor(cap)) bad(key, value);
    o.max_components = static_cast<int>(cap);
  } else if (key == "mixed_likelihood") o.mixed_likelihood = parse<bool>(bool_names, key, value);
  else if (key == "cond") o.cond = parse<Cond>(cond_names, key, value);
  else if (key == "cache_mb") {
    const double megabytes = parse_number(key, value);
    if (megabytes < 0.0 || megabytes > 1e9) bad(key, value);
    o.cache_mb = static_cast<std::size_t>(megabytes);
  }
  else throw std::invalid_argument(std::format("unknown option '{}'", key));
}

std::string to_string(const Options& o) {
  const std::string cap = o.max_components == Options::no_cap ? "none" : std::to_string(o.max_components);
  return std::format(
      "nu={} nugget={} nugget_cond={} singular={} defensive={} sort={} prune={} max_components={} "
      "mixed_likelihood={} cond={} cache_mb={}",
      o.nu, o.nugget, o.nugget_cond, name_of<Singular>(singular_names, o.singular), o.defensive, o.sort,
      name_of<Prune>(prune_names, o.prune), cap, o.mixed_likelihood, name_of<Cond>(cond_names, o.cond), o.cache_mb);
}

void validate(const Options& o) {
  const auto require = [](bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
  };
  require(o.nu > 0.0 && std::isfinite(o.nu), "nu must be positive and finite");
  require(o.nugget >= 0.0 && o.nugget_cond >= 0.0 && std::isfinite(o.nugget) && std::isfinite(o.nugget_cond),
          "nugget and nugget_cond must be >= 0 and finite");
  require(o.defensive >= 0.0 && o.defensive < 1.0, "defensive must be in [0, 1)");
  require(o.max_components >= 1, "max_components must be at least 1 (the prior)");
}

}  // namespace lmis
