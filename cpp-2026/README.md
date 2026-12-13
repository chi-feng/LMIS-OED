# LMIS in C++20

Layered multiple importance sampling (LMIS) estimates expected information gain (EIG) by
nested Monte Carlo for all parameters (*joint* EIG) or a subset (*focused* EIG).

## Build and run

Use a C++20 compiler and standard library with `std::format`, CMake 3.20 or newer and
Eigen 3.4 or newer (`brew install eigen` or `apt install libeigen3-dev`). Run from `cpp-2026/`.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build
./build/lmis-eig --model linear --dim 4 --design 0.8 --N 1000 --M 100 --reps 8 --threads 4
./build/lmis-eig --model mossbauer --design -1.3,0,1.3 --poi center --noise 0.1 --format csv
```

The default is focused EIG with LMIS. The Mössbauer example targets the line center.
`--target joint` skips the conditional integral. Use `--method prior` for prior sampling or
`--method is` for single importance sampling (`prune=none`). See `./build/lmis-eig --help`.

`--N` sets the outer sample size. `--M1` and `--M2` set the inner sample sizes for the marginal
and conditional likelihoods. `--M` sets both. Use positive decimal integers for counts.
With a fixed `--seed` (unsigned 64-bit integer), changing `--threads` preserves the estimates.
JSON is the default. CSV has one row per replicate, then `#` lines for settings and the summary.

- `eig` gives each replicate’s estimate in nats. For the linear-Gaussian model, `exact` is the
  closed-form EIG. `exact_inner` uses exact inner integrals on the same outer samples.
  `bias_paired` averages `eig - exact_inner` across successful replicates.
- A non-finite log likelihood ratio fails the replicate. The mean excludes failed replicates.
  The CLI exits with status 1 if all fail and 2 for invalid arguments.
- `components` averages the number of earlier proposals reused per outer sample. `ess`, `cess_ml`
  and `cess_cl` give mean effective sample sizes for posterior moments and the two likelihoods.

## Options

`--options NAME` selects a preset. Repeat `--set key=value` for overrides. Booleans accept
`true`, `false`, `1` and `0`. Use `lmis::Options` or `lmis::named_options("printed")` in C++.

| Option | Default | Meaning |
|---|---|---|
| `nu` | `2.5` | Positive, finite degrees of freedom for the multivariate *t* proposal. |
| `nugget` | `1e-3` | Finite, nonnegative shift on the posterior covariance diagonal. |
| `nugget_cond` | `0.0` | Finite, nonnegative diagonal shift of the conditional scale matrix. |
| `singular` | `raise` | On Cholesky failure, throw `lmis::SupportError` or use `jitter` to increase the diagonal and retry. |
| `defensive` | `0.0` | Prior fraction 0 ≤ δ < 1 in each inner proposal. For δ > 0, the prior-to-proposal density ratio is at most 1/δ. |
| `sort` | `true` | Sort outer samples by decreasing prior density. `false` keeps draw order. |
| `max_components` | `100` | Positive integer cap including the prior. Keep the proposals with the highest *t* densities at the current draw. `1` disables reuse. `none` removes the cap. |
| `prune` | `paper` | Within the cap, reuse proposals whose *t* density exceeds the prior at the current outer sample. `all` skips this test. `none` disables reuse. `ancestor` uses the older rule. |
| `mixed_likelihood` | `false` | `true` normalizes only the prior samples’ likelihoods before weighting. |
| `cond` | `gaussian` | For nuisance parameters, Gaussian conditioning sets the *t* location and scale. Other choices are the *t* conditional (`t`) or marginal (`marginal`). |
| `cache_mb` | `512` | Density cache per estimate in MiB (0 to 10⁹, rounded down). `0` disables caching. |

`printed` is the default. `printed_nocap` removes the mixture cap. `single_is` disables reuse.
For comparison with results from older versions of [`src/`](../src), use `quirk_2a`, `quirk_2b`,
`quirks`, `quirks_nocap` or `ancestor_2015`.

## Use as a library

Link to the CMake target `lmis`. Sample sizes follow the order `{N, M1, M2}`.

```cpp
#include "lmis/estimators.hpp"
#include <iostream>

int main() {
  const lmis::LinearGaussian linear(4, 0.8);
  lmis::Rng rng(1);
  const auto e = lmis::layered_mis(linear.model(), {1000, 100, 100}, lmis::Target::focused, {}, rng);
  const auto prior = lmis::nested_mc(linear.model(), {100, 1000, 1000}, lmis::Target::focused, rng);
  std::cout << e.eig << ' ' << prior.eig << ' ' << linear.eig_focused() << '\n';
}
```

## Adding a model

`lmis::Model` uses independent Gaussian priors and additive Gaussian noise. Each row of `x`
holds the parameters of interest first (here, amplitude), then nuisance parameters (log rate).
The forward map must be thread-safe and write a row of predictions to `g` for each row of `x`.

```cpp
#include "lmis/models.hpp"
#include <cstddef>
#include <vector>

lmis::Model decay(const std::vector<double>& times, double noise_sd) {
  const Eigen::Vector2d mean(1.0, 0.0), sd(0.5, 0.3);
  auto forward = [times](const lmis::ConstMatrixRef& x, lmis::MatrixRef g) {
    const auto rate = x.col(1).array().exp().eval();
    for (std::size_t j = 0; j < times.size(); ++j)
      g.col(j) = x.col(0).array() * (-times[j] * rate).exp();
  };
  return {"decay", mean, sd, /* n_theta = */ 1, times.size(), noise_sd, forward};
}
```

To use this model in `lmis-eig`, add it to `run` in [`src/main.cpp`](src/main.cpp).

## Files

| Path | Contents |
|---|---|
| [`include/lmis/`](include/lmis), [`src/`](src) | Library headers, implementation and `lmis-eig` |
| [`tests/`](tests) | CTest runs `unit`, `exact` (Python replay), `statistical`, `cli` and `consumer` (a separate CMake project). |
