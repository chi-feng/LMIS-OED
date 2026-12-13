// Random numbers. The estimators consume three kinds of draws (standard normal, chi-square,
// uniform) and ask for them in batches through RandomSource, so a recorded stream can be replayed
// in place of the generator (tests/tests.cpp does that to reproduce the Python reference exactly).
#pragma once

#include <array>
#include <cstdint>
#include <span>

namespace lmis {

/// A source of independent draws. One virtual call fills a whole batch, never one per sample.
class RandomSource {
 public:
  virtual ~RandomSource() = default;
  virtual void normal(std::span<double> out) = 0;                  ///< N(0, 1)
  virtual void chi_square(double dof, std::span<double> out) = 0;  ///< chi-square, dof > 0
  virtual void uniform(std::span<double> out) = 0;                 ///< U[0, 1)
};

/// The generator used in production: xoshiro256++ (Blackman & Vigna 2019) with a ziggurat normal
/// sampler (Marsaglia & Tsang 2000, in Doornik's 2005 form) and the Marsaglia-Tsang gamma sampler.
/// Nothing from <random> is used, so a (seed, stream) pair gives the same numbers on every
/// standard library. Different streams of one seed are statistically independent: that is what
/// makes replicate r of a run reproducible whatever thread computes it.
class Rng final : public RandomSource {
 public:
  explicit Rng(std::uint64_t seed, std::uint64_t stream = 0);

  void normal(std::span<double> out) override;
  void chi_square(double dof, std::span<double> out) override;
  void uniform(std::span<double> out) override;

 private:
  std::uint64_t next();
  double next_uniform();  // (0, 1): safe to take the logarithm of
  double next_normal();
  double next_gamma(double shape);

  std::array<std::uint64_t, 4> state_;
};

}  // namespace lmis
