#include "lmis/random.hpp"

#include <bit>
#include <cmath>

namespace lmis {
namespace {

// SplitMix64 output function: a bijective mixer of 64-bit integers.
constexpr std::uint64_t mix(std::uint64_t z) {
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}
constexpr std::uint64_t golden = 0x9e3779b97f4a7c15ULL;

// Ziggurat tables for the density f(x) = exp(-x^2 / 2), x >= 0, cut into 256 strips of equal
// area v: strip i > 0 is the rectangle [0, x[i]] between the heights f(x[i]) and f(x[i + 1]);
// strip 0 is the base, the rectangle [0, r] under f(r) plus the tail beyond r.
struct Ziggurat {
  static constexpr int strips = 256;
  static constexpr double r = 3.6541528853610088, v = 4.92867323399e-3;
  std::array<double, strips + 1> x;
  std::array<double, strips> ratio;  // x[i + 1] / x[i]: below it a point is under the curve for sure

  Ziggurat() {
    double f = std::exp(-0.5 * r * r);
    x[0] = v / f;  // width the base strip would have as a rectangle of height f(r)
    x[1] = r;
    for (int i = 2; i < strips; ++i) {
      x[i] = std::sqrt(-2.0 * std::log(v / x[i - 1] + f));
      f = std::exp(-0.5 * x[i] * x[i]);
    }
    x[strips] = 0.0;
    for (int i = 0; i < strips; ++i) ratio[i] = x[i + 1] / x[i];
  }
};

const Ziggurat& ziggurat() {
  static const Ziggurat table;
  return table;
}

}  // namespace

// The four state words are consecutive SplitMix64 outputs, as the authors of xoshiro recommend.
// The starting point mix(mix(seed) + stream) scatters the streams of one seed over the 64-bit
// range, so two of them never start within a few SplitMix64 steps of each other.
Rng::Rng(std::uint64_t seed, std::uint64_t stream) {
  std::uint64_t counter = mix(mix(seed + golden) + stream);
  for (auto& word : state_) word = mix(counter += golden);
}

std::uint64_t Rng::next() {
  auto& s = state_;
  const std::uint64_t result = std::rotl(s[0] + s[3], 23) + s[0];
  const std::uint64_t t = s[1] << 17;
  s[2] ^= s[0];
  s[3] ^= s[1];
  s[1] ^= s[2];
  s[0] ^= s[3];
  s[2] ^= t;
  s[3] = std::rotl(s[3], 45);
  return result;
}

double Rng::next_uniform() { return (static_cast<double>(next() >> 11) + 0.5) * 0x1.0p-53; }

double Rng::next_normal() {
  const Ziggurat& zig = ziggurat();
  for (;;) {
    const std::uint64_t bits = next();
    const std::size_t i = bits & 0xFF;  // strip: the low byte; position: the top 53 bits
    const double u = 2.0 * (static_cast<double>(bits >> 11) * 0x1.0p-53) - 1.0;
    if (std::abs(u) < zig.ratio[i]) return u * zig.x[i];  // about 99% of the draws end here
    if (i == 0) {
      // Base strip, outside [0, r]: sample the tail beyond r (Marsaglia 1964).
      double x, y;
      do {
        x = std::log(next_uniform()) / Ziggurat::r;
        y = std::log(next_uniform());
      } while (-2.0 * y < x * x);
      return u < 0.0 ? x - Ziggurat::r : Ziggurat::r - x;
    }
    // Wedge between the rectangle and the curve: accept with probability proportional to f.
    const double x = u * zig.x[i];
    const double f0 = std::exp(-0.5 * (zig.x[i] * zig.x[i] - x * x));
    const double f1 = std::exp(-0.5 * (zig.x[i + 1] * zig.x[i + 1] - x * x));
    if (f1 + next_uniform() * (f0 - f1) < 1.0) return x;
  }
}

// Gamma(shape, 1) by Marsaglia & Tsang (2000). Their method needs shape >= 1; a smaller shape
// is reached through Gamma(shape) = Gamma(shape + 1) * U^(1 / shape).
double Rng::next_gamma(double shape) {
  if (shape < 1.0) return next_gamma(shape + 1.0) * std::pow(next_uniform(), 1.0 / shape);
  const double d = shape - 1.0 / 3.0, c = 1.0 / std::sqrt(9.0 * d);
  for (;;) {
    double x, v;
    do {
      x = next_normal();
      v = 1.0 + c * x;
    } while (v <= 0.0);
    v = v * v * v;
    const double u = next_uniform(), x2 = x * x;
    if (u < 1.0 - 0.0331 * x2 * x2) return d * v;  // squeeze: no logarithm in most cases
    if (std::log(u) < 0.5 * x2 + d * (1.0 - v + std::log(v))) return d * v;
  }
}

void Rng::normal(std::span<double> out) {
  for (double& value : out) value = next_normal();
}

void Rng::chi_square(double dof, std::span<double> out) {
  for (double& value : out) value = 2.0 * next_gamma(0.5 * dof);
}

void Rng::uniform(std::span<double> out) {
  for (double& value : out) value = static_cast<double>(next() >> 11) * 0x1.0p-53;
}

}  // namespace lmis
