# LMIS in Python

Nested Monte Carlo estimates expected information gain (EIG) for all parameters (*joint* EIG)
or a subset (*focused* EIG). Choose prior sampling, single importance sampling or layered
multiple importance sampling (LMIS) for the inner integrals.

## Setup and tests

Use Python 3.11 or newer. Run from `python/`.

```bash
python -m pip install -r requirements.txt
python -m pytest
```

Pytest skips four tests without the paper’s plot data in `../figure-data/`.

## Use

The Mössbauer example targets the line center. To run elsewhere, add `python/` to `PYTHONPATH`.

```python
import numpy as np
import lmis as oed

model = oed.Mossbauer(design=(-1.3, 0.0, 1.3), poi="center", noise_sd=0.1)
rng = np.random.default_rng(1)
result = oed.lmis(model, N=1000, M1=100, M2=100, rng=rng)
print(result.eig)  # focused EIG
print(oed.lmis(model, 1000, 100, 100, rng, focused=False).eig)  # joint EIG
print(oed.nmc_prior(model, 100, 1000, 1000, rng).eig)  # prior sampling
single = oed.LMISOptions(prune="none")
print(oed.lmis(model, 1000, 100, 100, rng, opts=single).eig)  # single importance sampling

linear = oed.LinearGaussian(n=4, d=0.8)
print(linear.eig_focused(), linear.eig_joint())  # closed-form EIG
```

`N` is the outer sample size. `M1` and `M2` are the inner sample sizes for the marginal and
conditional likelihoods. Pass all three as positive integers. Joint EIG skips the conditional integral.

With finite outer data, `lmis` and `nmc_prior` check each log likelihood ratio before averaging
and raise `oed.SupportError` for non-finite terms. The sum can overflow. Check `np.isfinite(result.eig)`.

## Options

Pass `opts=oed.LMISOptions(...)` to `oed.lmis`. The default is `oed.PRINTED`.

| Option | Default | Meaning |
|---|---|---|
| `nu` | `2.5` | Positive, finite degrees of freedom for the multivariate *t* proposal. |
| `nugget` | `1e-3` | Finite, nonnegative shift on the posterior covariance diagonal. |
| `nugget_cond` | `0.0` | Finite, nonnegative diagonal shift of the conditional scale matrix. |
| `singular` | `"raise"` | On Cholesky failure, raise `oed.SupportError` or use `"jitter"` to increase the diagonal and retry. |
| `defensive` | `0.0` | Prior fraction 0 ≤ δ < 1 in each inner proposal. For δ > 0, the prior-to-proposal density ratio is at most 1/δ. |
| `sort` | `True` | Sort outer samples by decreasing prior density. `False` keeps draw order. |
| `max_components` | `100` | Positive integer cap including the prior. Keep the proposals with the highest *t* densities at the current draw. `1` disables reuse. `None` removes the cap. |
| `prune` | `"paper"` | Within the cap, reuse proposals whose *t* density exceeds the prior at the current outer sample. `"all"` skips this test. `"none"` disables reuse. `"ancestor"` uses the older rule. |
| `mixed_likelihood` | `False` | `True` normalizes only the prior samples’ likelihoods before weighting. |
| `cond` | `"gaussian"` | For nuisance parameters, Gaussian conditioning sets the *t* location and scale. Other choices are the *t* conditional (`"t"`) or marginal (`"marginal"`). |
| `weight_cutoff` | `37.0` | Positive gap below the maximum log weight for skipping samples. Small cutoffs can change the estimate or discard all samples through rounding. `None` and the log-domain fallback keep all samples. |

For comparison with older [`src/`](../src) results, use `opts=oed.ANCESTOR_QUIRKS`
(`prune="ancestor"`, `mixed_likelihood=True`) or `opts=oed.ANCESTOR_2015` (also `nugget_cond=1e-3`).

## Files

| Path | Contents |
|---|---|
| [`lmis/estimators.py`](lmis/estimators.py) | Estimators and `LMISOptions` |
| [`lmis/models.py`](lmis/models.py) | `LinearGaussian` and `Mossbauer`. Use integers for `n` and `n_theta` in `LinearGaussian`. |
| `lmis/mossbauer_quad.py` | Mössbauer quadrature for the marginal likelihood and for conditionals given the line center or offset |
| `lmis/runner.py`, `lmis/tasks.py` | Seeded parallel replicates |
| [`tests/`](tests) | `naive_lmis.py` follows Algorithms 1 and 2. |
