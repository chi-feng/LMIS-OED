"""Settings that are out of range or not finite are refused when they are given, and an estimate
that is not finite is an error, not a result."""
from dataclasses import replace

import numpy as np
import pytest

from lmis import (PRINTED, LinearGaussian, LMISOptions, Mossbauer, SupportError, exact_inner, lmis,
                  nmc_prior, posterior_is)

np.seterr(all="ignore")
NAN, INF = float("nan"), float("inf")


@pytest.mark.parametrize("kw", [
    dict(nu=NAN), dict(nu=INF), dict(nu=0.0), dict(nu=-1.0),
    dict(nugget=NAN), dict(nugget=INF), dict(nugget=-1e-3),
    dict(nugget_cond=NAN), dict(nugget_cond=INF), dict(nugget_cond=-1e-3),
    dict(defensive=NAN), dict(defensive=1.0), dict(defensive=-0.1),
    dict(max_components=0), dict(max_components=-1), dict(max_components=2.5),
    dict(weight_cutoff=0.0), dict(weight_cutoff=-1.0), dict(weight_cutoff=NAN),
], ids=lambda kw: "{}={}".format(*next(iter(kw.items()))))
def test_options_out_of_range_are_refused(kw):
    with pytest.raises(ValueError, match=next(iter(kw))):
        LMISOptions(**kw)


def test_options_at_the_edge_of_their_range_are_accepted():
    model = LinearGaussian(4, 0.8)
    for kw in (dict(nugget=0.0, singular="jitter"), dict(max_components=None), dict(weight_cutoff=None),
               dict(weight_cutoff=1e-3), dict(defensive=0.0), dict(nu=0.5)):
        assert np.isfinite(lmis(model, 30, 4, 4, np.random.default_rng(1), LMISOptions(**kw)).eig)
    # a cap of one component is the prior alone: no reuse, which is what prune="none" does
    capped = lmis(model, 30, 4, 4, np.random.default_rng(1), LMISOptions(max_components=1), diagnostics=True)
    single = lmis(model, 30, 4, 4, np.random.default_rng(1), LMISOptions(prune="none"))
    assert capped.diag["ncomp"].max() == 0 and capped.eig == single.eig


@pytest.mark.parametrize("sizes", [(0, 5, 5), (5, 0, 5), (5, 5, 0), (-1, 5, 5), (5, 2.5, 5)])
def test_sample_sizes_must_be_positive_integers(sizes):
    model, rng = LinearGaussian(4, 0.8), np.random.default_rng(1)
    for estimator in (lmis, nmc_prior, posterior_is):
        with pytest.raises(ValueError, match="sample sizes"):
            estimator(model, *sizes, rng)
    with pytest.raises(ValueError, match="sample sizes"):
        exact_inner(model, 0, rng)


@pytest.mark.parametrize("build", [
    lambda: LinearGaussian(4, NAN),
    lambda: LinearGaussian(4, 0.8, k=INF),
    lambda: LinearGaussian(4, 0.8, noise_sd=NAN),
    lambda: LinearGaussian(4, 0.8, noise_sd=INF),
    lambda: LinearGaussian(4, 0.8, noise_sd=0.0),
    lambda: LinearGaussian(4, 0.8, noise_sd=-0.4),
    lambda: LinearGaussian(4, 0.8, n_theta=0),
    lambda: LinearGaussian(4, 0.8, n_theta=5),
    lambda: LinearGaussian(0, 0.8),
    lambda: Mossbauer((NAN, 0.0, 1.3)),
    lambda: Mossbauer((-1.3, INF)),
    lambda: Mossbauer(()),
    lambda: Mossbauer(noise_sd=INF),
    lambda: Mossbauer(noise_sd=0.0),
], ids=["d=nan", "k=inf", "noise=nan", "noise=inf", "noise=0", "noise<0", "n_theta=0", "n_theta>dim", "dim=0",
        "design=nan", "design=inf", "design=()", "moss noise=inf", "moss noise=0"])
def test_models_refuse_settings_that_are_not_finite_or_out_of_range(build):
    with pytest.raises(ValueError):
        build()


@pytest.mark.parametrize("seed", [1, 1000])
def test_an_estimate_that_is_not_finite_is_an_error(seed):
    # t distributions with 0.001 degrees of freedom: their draws overflow, so the single inner
    # sample has likelihood zero and the inner estimate is zero. (Seed 1 used to return NaN, seed
    # 1000 infinity.)
    model = Mossbauer((-1.3, 0.0, 1.3), "center")
    with pytest.raises(SupportError, match="outer sample 1 of 1"):
        lmis(model, 1, 1, 1, np.random.default_rng(seed), replace(PRINTED, nu=0.001))


class _FailsAfterTheOuterSamples(LinearGaussian):
    """The forward map works for the outer samples (its first call) and returns NaN afterwards, so
    every inner sample has likelihood zero."""
    calls = 0

    def forward(self, x):
        self.calls += 1
        g = super().forward(x)
        return g if self.calls == 1 else np.full_like(g, np.nan)


@pytest.mark.parametrize("focused", [True, False])
def test_inner_estimates_of_zero_are_an_error(focused):
    for estimator in (lmis, nmc_prior):
        with pytest.raises(SupportError, match="outer sample 1 of 6"):
            estimator(_FailsAfterTheOuterSamples(2, 0.8), 6, 3, 3, np.random.default_rng(3), focused=focused)
