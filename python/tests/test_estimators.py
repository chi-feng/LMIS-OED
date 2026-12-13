"""The estimators: agreement with a literal transcription of the algorithm, convergence to the
closed form, and the explicit switches (nugget / support condition, defensive component, quirks)."""
from dataclasses import replace
from functools import partial

import numpy as np
import pytest
from scipy.stats import multivariate_t

from lmis import (ANCESTOR_QUIRKS, PRINTED, LinearGaussian, LMISOptions, Mossbauer, SupportError,
                  lmis, nmc_prior)
from lmis.estimators import _t_logpdf, _t_sample
from lmis.linalg import neg_power, pack_precision, quad_features, t_logconst
from lmis.runner import run_replicates, summarize
from lmis.tasks import eig_task, lmis_variants_task

from naive_lmis import naive_lmis

np.seterr(all="ignore")


# ---- building blocks ---------------------------------------------------------------------------
def test_t_density_and_sampler():
    rng = np.random.default_rng(0)
    A = rng.standard_normal((3, 3))
    S = A @ A.T + 0.1 * np.eye(3)
    mean = np.array([0.3, -1.0, 2.0])
    L = np.linalg.cholesky(S)
    x = rng.standard_normal((50, 3)) * 3
    assert np.allclose(_t_logpdf(x, mean, L, 2.5), multivariate_t(mean, S, df=2.5).logpdf(x), rtol=0, atol=1e-12)
    xs = _t_sample(rng, mean, L, 6.0, 400_000)       # nu = 6: covariance = S * nu / (nu - 2)
    assert np.allclose(xs.mean(axis=0), mean, atol=0.02)
    assert np.allclose(np.cov(xs.T), S * 6.0 / 4.0, rtol=0.05, atol=0.02)


def test_quadratic_feature_mahalanobis_and_fast_power():
    rng = np.random.default_rng(1)
    p = 4
    iu = np.triu_indices(p)
    A = rng.standard_normal((p, p))
    P = np.linalg.inv(A @ A.T + 0.05 * np.eye(p))
    mu, c = rng.standard_normal(p), rng.standard_normal(p)
    x = rng.standard_normal((200, p)) * 2
    v = mu - c
    coef = np.concatenate([pack_precision(P, iu), -2 * P @ v, [v @ P @ v]])
    d2 = quad_features(x - c, iu) @ coef
    assert np.allclose(d2, np.einsum("ia,ab,ib->i", x - mu, P, x - mu), rtol=1e-11, atol=1e-11)
    t = 1.0 + rng.random(1000) * 50
    for e in (3.25, 5.25, 2.75, 3.0, 0.5, 2.6):
        assert np.allclose(neg_power(t, e), t ** (-e), rtol=1e-13, atol=0)
    assert np.isclose(t_logconst(2.5, 4) - 0.5 * np.log(np.linalg.det(np.eye(4))),
                      multivariate_t(np.zeros(4), np.eye(4), df=2.5).logpdf(np.zeros(4)))


# ---- the optimised implementation equals the literal algorithm ----------------------------------
VARIANTS = {
    "printed": {},
    "quirk_2a": dict(mixed_likelihood=True),
    "quirk_2b": dict(prune="ancestor"),
    "quirks": dict(mixed_likelihood=True, prune="ancestor"),
    "all_components": dict(prune="all"),
    "single_is": dict(prune="none"),
    "cap_5": dict(max_components=5),
    "defensive": dict(defensive=0.1),
    "cond_t": dict(cond="t"),
    "cond_marginal": dict(cond="marginal"),
    "nugget_twice_as_in_2015": dict(nugget_cond=1e-3),
}


@pytest.mark.parametrize("name", list(VARIANTS))
@pytest.mark.parametrize("model", [LinearGaussian(4, 0.8), Mossbauer((-1.3, 0, 1.3), "center")],
                         ids=["linear4d", "mossbauer"])
def test_matches_literal_transcription(name, model):
    kw = VARIANTS[name]
    N, M = 70, 12
    ref, ml, cl, mus = naive_lmis(model, N, M, M, np.random.default_rng(42), **kw)
    for cutoff in (37.0, None):
        r = lmis(model, N, M, M, np.random.default_rng(42), replace(PRINTED, weight_cutoff=cutoff, **kw),
                 diagnostics=True)
        assert np.allclose(r.diag["mu"], mus, rtol=1e-8, atol=1e-8)
        assert np.allclose(r.log_ml, ml, rtol=1e-8, atol=1e-8)
        assert np.allclose(r.log_cl, cl, rtol=1e-8, atol=1e-8)
        assert r.eig == pytest.approx(ref, abs=1e-9)


def test_joint_eig_matches_literal_transcription():
    model = LinearGaussian(4, 0.3)
    ref, ml, cl, _ = naive_lmis(model, 60, 10, 10, np.random.default_rng(7), focused=False)
    r = lmis(model, 60, 10, 10, np.random.default_rng(7), focused=False)
    assert np.allclose(r.log_ml, ml, rtol=0, atol=1e-8) and np.allclose(r.log_cl, cl, rtol=0, atol=1e-12)
    assert r.n_evals == 60 * (1 + 10)


def test_weight_cutoff_is_only_a_speedup():
    model = LinearGaussian(8, 0.8)
    a = lmis(model, 300, 30, 30, np.random.default_rng(9), PRINTED)
    b = lmis(model, 300, 30, 30, np.random.default_rng(9), replace(PRINTED, weight_cutoff=None))
    assert a.eig == pytest.approx(b.eig, abs=1e-10)


# ---- convergence to the closed form -------------------------------------------------------------
def _paired(model, N, M, reps, seed, focused=True, opts=PRINTED):
    """Replicates of [U_tilde (exact inner), U_hat] on common outer samples."""
    out = run_replicates(partial(lmis_variants_task, model=model, N=N, M=M, variants=(opts,),
                                 focused=focused), reps, seed=seed, procs=4, quiet=True)
    return out[:, 0], out[:, 1]


def test_lmis_inner_estimates_converge_to_exact_4d():
    # On the same outer samples, the difference to the closed-form inner quantities isolates the
    # inner-estimator error (no outer-loop noise).
    model = LinearGaussian(4, 0.8)
    r = lmis(model, 1500, 300, 300, np.random.default_rng(2026), diagnostics=True)
    X, Y = r.diag["X"], r.diag["Y"]
    d_ml = r.log_ml - model.log_marginal(Y)
    d_cl = r.log_cl - model.log_conditional(Y, X[:, :1])
    assert abs(d_ml.mean()) < 0.006 and abs(d_cl.mean()) < 0.006
    assert abs(np.mean(d_cl - d_ml)) < 0.003
    assert np.median(np.abs(d_ml)) < 0.04 and np.median(np.abs(d_cl)) < 0.04


def test_lmis_inner_estimates_8d_typical_case_and_tail():
    # In 8 dimensions the typical inner estimate is accurate, but for the few per cent of outer
    # samples deepest in the prior tail the recycled samples miss the posterior and both inner
    # estimates come out far too small (the "deterioration in the tails" of section 4.1.3). The
    # two errors largely cancel in U_hat. This test pins that behaviour down.
    model = LinearGaussian(8, 0.8)
    r = lmis(model, 1500, 300, 300, np.random.default_rng(2026), diagnostics=True)
    X, Y = r.diag["X"], r.diag["Y"]
    d_ml = r.log_ml - model.log_marginal(Y)
    d_cl = r.log_cl - model.log_conditional(Y, X[:, :1])
    assert np.median(np.abs(d_ml)) < 0.08 and np.median(np.abs(d_cl)) < 0.08
    assert np.mean(np.abs(d_ml) > 1.0) < 0.10             # a minority of outer samples ...
    assert d_ml.mean() < -0.05                            # ... drags the mean of log p_hat(y) down
    late = np.abs(d_ml[-300:]).mean() > 3 * np.abs(d_ml[:300]).mean()
    assert late                                           # and they are the last ones in the ordering
    assert abs(np.mean(d_cl - d_ml)) < 0.12               # net effect on the EIG estimate


@pytest.mark.parametrize("n,tol", [(4, 0.015), (8, 0.09)])
def test_lmis_eig_against_closed_form(n, tol):
    # Fig. 7 allocation N = 2211, M = 22 (about 1e5 model evaluations), algorithm as printed.
    # 4-D: bias about 0.008. 8-D: about 0.065 (the published curve has 0.032).
    model = LinearGaussian(n, 0.8)
    u_tilde, u_hat = _paired(model, 2211, 22, 16, seed=1)
    bias = np.mean(u_hat - u_tilde)
    bias_se = np.std(u_hat - u_tilde, ddof=1) / 4.0
    assert abs(bias) < tol + 3 * bias_se
    s = summarize(u_hat, model.eig_focused())
    assert abs(s["bias"]) < tol + 4 * s["bias_se"]
    assert s["var"] < 3.0 / 2211                           # near the outer-sampling floor D_1 / N
    # the exact-inner estimator on the same samples is unbiased for the closed form
    assert abs(u_tilde.mean() - model.eig_focused()) < 4 * u_tilde.std(ddof=1) / 4.0


@pytest.mark.parametrize("focused,tol", [(True, 0.012), (False, 0.03)])
def test_lmis_joint_and_focused_4d(focused, tol):
    model = LinearGaussian(4, 0.8)
    exact = model.eig_focused() if focused else model.eig_joint()
    u_tilde, u_hat = _paired(model, 1000, 100, 12, seed=3, focused=focused)
    bias = np.mean(u_hat - u_tilde)
    assert abs(bias) < tol + 3 * np.std(u_hat - u_tilde, ddof=1) / np.sqrt(12)
    assert abs(u_hat.mean() - exact) < tol + 4 * u_hat.std(ddof=1) / np.sqrt(12)


def test_lmis_bias_decreases_with_budget():
    model = LinearGaussian(4, 0.8)
    b = []
    for N, M in ((373, 3), (1232, 12)):
        u_tilde, u_hat = _paired(model, N, M, 24, seed=N)
        b.append(np.mean(u_hat - u_tilde))
    assert b[0] > 3 * b[1] > 0


@pytest.mark.parametrize("n", [4, 8])
def test_nested_mc_prior_converges(n):
    # wide likelihood (weakly informative design), so that prior sampling is accurate
    model = LinearGaussian(n, 0.5, k=1.0, noise_sd=2.0)
    r = nmc_prior(model, 400, 20000, 20000, np.random.default_rng(4), diagnostics=True)
    X, Y = r.diag["X"], r.diag["Y"]
    d_ml = r.log_ml - model.log_marginal(Y)
    d_cl = r.log_cl - model.log_conditional(Y, X[:, :1])
    assert np.abs(d_ml).mean() < 0.03 and np.abs(d_cl).mean() < 0.03
    assert abs(d_ml.mean()) < 0.003 and abs(d_cl.mean()) < 0.003
    assert np.abs(d_ml).max() < 0.4 and np.abs(d_cl).max() < 0.4


def test_nested_mc_bias_is_positive_and_scales_like_one_over_M():
    # Fig. 8: prior-sampling bias halves when M doubles (4-D, d = 0.8, N = 100)
    model = LinearGaussian(4, 0.8)
    b = []
    for M in (400, 800):
        est = run_replicates(partial(eig_task, model=model, method="prior", N=100, M=M), 400, seed=M,
                             procs=4, quiet=True)[:, 0]
        b.append(summarize(est, model.eig_focused()))
    assert b[0]["bias"] > 0 and b[1]["bias"] > 0
    ratio = b[0]["bias"] / b[1]["bias"]
    assert 1.5 < ratio < 2.6


# ---- explicit switches --------------------------------------------------------------------------
def test_support_condition_without_nugget():
    # Tiny noise: almost all self-normalised weight sits on one prior sample, the covariance
    # estimate is singular and a t distribution with that scale matrix has no density.
    model = LinearGaussian(4, 0.8, noise_sd=1e-3)
    with pytest.raises(SupportError):
        lmis(model, 40, 5, 5, np.random.default_rng(0), replace(PRINTED, nugget=0.0))
    # the same run goes through with the nugget, or with the explicit numerical floor
    assert np.isfinite(lmis(model, 40, 5, 5, np.random.default_rng(0), PRINTED).eig)
    r = lmis(model, 40, 5, 5, np.random.default_rng(0), replace(PRINTED, nugget=0.0, singular="jitter"))
    assert np.isfinite(r.log_ml).all()


def test_nugget_makes_scale_matrices_positive_definite():
    model = LinearGaussian(4, 0.8, noise_sd=1e-3)
    r = lmis(model, 60, 5, 5, np.random.default_rng(1), replace(PRINTED, nugget=1e-3))
    assert np.isfinite(r.log_ml).all() and np.isfinite(r.log_cl).all()


def test_defensive_component_bounds_the_weights():
    # with q = (1 - delta) t + delta prior the weight prior / q is at most 1 / delta, so
    # p_hat(y) <= max likelihood / delta ... checked through the estimator's log_ml upper bound
    model = LinearGaussian(4, 0.8)
    delta = 0.2
    r = lmis(model, 200, 20, 20, np.random.default_rng(5), replace(PRINTED, defensive=delta), diagnostics=True)
    max_loglik = -model.n_obs * (0.5 * np.log(2 * np.pi) + np.log(model.noise_sd))
    assert (r.log_ml <= max_loglik - np.log(delta) + 1e-9).all()
    assert (r.log_cl <= max_loglik - np.log(delta) + 1e-9).all()
    assert np.isfinite(r.eig)
    with pytest.raises(ValueError):
        LMISOptions(defensive=1.0)


def test_defensive_estimator_still_converges():
    model = LinearGaussian(4, 0.8)
    est = run_replicates(partial(eig_task, model=model, method="lmis", N=1232, M=12,
                                 opts=replace(PRINTED, defensive=0.1)), 16, seed=8, procs=4, quiet=True)[:, 0]
    s = summarize(est, model.eig_focused())
    assert abs(s["bias"]) < 0.05 + 3 * s["bias_se"]


def test_quirks_change_efficiency_not_the_target():
    # both quirks act only on the biasing distributions: fewer reused components, same limit
    model = Mossbauer((-1.3, 0, 1.3), "center")
    a = lmis(model, 600, 60, 60, np.random.default_rng(6), PRINTED, diagnostics=True)
    b = lmis(model, 600, 60, 60, np.random.default_rng(6), ANCESTOR_QUIRKS, diagnostics=True)
    assert np.array_equal(a.diag["Y"], b.diag["Y"])                 # same outer samples
    assert b.diag["ncomp"].mean() < a.diag["ncomp"].mean()          # stricter pruning test
    assert abs(a.eig - b.eig) < 0.08


def test_seeding_is_independent_of_process_count():
    model = LinearGaussian(4, 0.8)
    task = partial(eig_task, model=model, method="lmis", N=60, M=6)
    a = run_replicates(task, 6, seed=123, procs=1, quiet=True)
    b = run_replicates(task, 6, seed=123, procs=3, quiet=True)
    assert np.array_equal(a, b)
    c = run_replicates(task, 6, seed=124, procs=3, quiet=True)
    assert not np.array_equal(a, c)


def test_variants_run_separately_equal_variants_run_together(tmp_path):
    # The figure scripts store each LMIS version as its own job, seeded like the others of its
    # configuration, and can add a version later (--replot). That is only legitimate if a version
    # run alone gives exactly what it gives next to the others, and if the cache returns it.
    from lmis.runner import run_many
    model = LinearGaussian(4, 0.8)
    both = partial(lmis_variants_task, model=model, N=80, M=8, variants=(PRINTED, ANCESTOR_QUIRKS))
    one = [partial(lmis_variants_task, model=model, N=80, M=8, variants=(o,)) for o in (PRINTED, ANCESTOR_QUIRKS)]
    a = run_replicates(both, 4, seed=77, procs=1, quiet=True)            # U_tilde, e1, n1, e2, n2
    cache = str(tmp_path / "raw.npz")
    first = run_many([("p", one[0], 4, 77)], procs=1, quiet=True, cache=cache, reuse=True)
    second = run_many([("p", one[0], 4, 77), ("q", one[1], 4, 77)], procs=1, quiet=True, cache=cache, reuse=True)
    assert np.array_equal(first["p"], a[:, [0, 1, 2]])
    assert np.array_equal(second["p"], first["p"])                          # reused, not recomputed
    assert np.array_equal(second["q"], a[:, [0, 3, 4]])
    third = run_many([("q", one[1], 4, 77), ("p", one[0], 4, 77)], procs=1, quiet=True, cache=cache, reuse=True)
    assert np.array_equal(third["p"], first["p"]) and np.array_equal(third["q"], second["q"])
    # a different replicate count is never served from the cache
    fourth = run_many([("p", one[0], 3, 77)], procs=1, quiet=True, cache=cache, reuse=True)
    assert fourth["p"].shape[0] == 3 and np.array_equal(fourth["p"], first["p"][:3])
    # a run without reuse recomputes its own job and keeps the stored results of the others
    run_many([("p", one[0], 4, 77)], procs=1, quiet=True, cache=cache, reuse=False)
    with np.load(cache) as data:
        assert repr("q") in data.files and np.array_equal(data[repr("q")], second["q"])
