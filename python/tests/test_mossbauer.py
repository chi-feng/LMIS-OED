"""Mossbauer model, the quadrature reference, and the recovered sample allocations."""
from functools import partial

import numpy as np
import pytest
from scipy.stats import norm

from lmis import Mossbauer, lmis, nmc_prior
from lmis import figdata as fd
from lmis.mossbauer_quad import MossbauerQuadrature
from lmis.runner import run_replicates, summarize
from lmis.tasks import eig_task

np.seterr(all="ignore")
D_STAR = (-1.3, 0.0, 1.3)


def test_forward_model_and_log_priors():
    m = Mossbauer(D_STAR, "center")
    x = np.array([[0.2, np.log(0.7), np.log(1.3), np.log(2.5)]])
    c, w, h, o = 0.2, 0.7, 1.3, 2.5
    expect = o - h * w**2 / (w**2 + (c - np.array(D_STAR)) ** 2)
    assert np.allclose(m.forward(x)[0], expect, atol=1e-13)
    # priors are on the logarithms, with standard deviations (not variances) 1, 0.3, 0.3, 0.2
    lp = (norm.logpdf(0.2, 0, 1) + norm.logpdf(np.log(0.7), 0, 0.3) + norm.logpdf(np.log(1.3), 0, 0.3)
          + norm.logpdf(np.log(2.5), 1.0, 0.2))
    assert m.log_prior(x)[0] == pytest.approx(lp, abs=1e-12)
    lpe = lp - norm.logpdf(0.2, 0, 1)
    assert m.log_prior_eta(x[:, 1:])[0] == pytest.approx(lpe, abs=1e-12)   # normalised p(eta | theta)


def test_parameter_of_interest_permutation():
    mc, mo = Mossbauer(D_STAR, "center"), Mossbauer(D_STAR, "offset")
    xn = np.array([[0.2, -0.1, 0.3, 1.1]])                    # natural order
    xo = xn[:, mo.perm]                                       # offset first
    assert np.allclose(mo.forward(xo), mc.forward(xn))
    assert mo.log_prior(xo)[0] == pytest.approx(mc.log_prior(xn)[0])
    assert mo.prior_mean[0] == 1.0 and mo.prior_sd[0] == 0.2
    assert np.allclose(mo.natural(xo), xn)


def test_overflowing_samples_get_zero_likelihood():
    m = Mossbauer(D_STAR, "center")
    x = np.array([[0.0, 0.0, 800.0, 800.0], [0.0, 0.0, 0.0, 1.0]])
    ll = m.log_lik(np.zeros(3), m.forward(x))
    assert ll[0] == -np.inf and np.isfinite(ll[1])


def test_quadrature_against_brute_force_monte_carlo():
    m = Mossbauer(D_STAR, "center")
    q = MossbauerQuadrature(D_STAR)
    rng = np.random.default_rng(1)
    X = m.sample_prior(rng, 2)
    Y = m.forward(X) + m.sample_noise(rng, 2)
    lm, lc = q.log_marginal(Y), q.log_conditional(Y, X[:, 0])
    xs = m.sample_prior(np.random.default_rng(2), 3_000_000)
    g = m.forward(xs)
    for i in range(2):
        lik = np.exp(m.log_lik(Y[i], g))
        se = lik.std() / lik.mean() / np.sqrt(lik.size)
        assert lm[i] == pytest.approx(np.log(lik.mean()), abs=4.5 * se)
        xc = xs.copy()
        xc[:, 0] = X[i, 0]
        lik = np.exp(m.log_lik(Y[i], m.forward(xc)))
        se = lik.std() / lik.mean() / np.sqrt(lik.size)
        assert lc[i] == pytest.approx(np.log(lik.mean()), abs=4.5 * se)


def test_quadrature_offset_conditional():
    m = Mossbauer(D_STAR, "offset")
    q = MossbauerQuadrature(D_STAR, poi="offset", step_c=0.08, step_w=0.08, step_h=0.05)
    rng = np.random.default_rng(3)
    X = m.sample_prior(rng, 1)
    Y = m.forward(X) + m.sample_noise(rng, 1)
    xs = m.sample_prior(np.random.default_rng(4), 3_000_000)
    xs[:, 0] = X[0, 0]
    lik = np.exp(m.log_lik(Y[0], m.forward(xs)))
    se = lik.std() / lik.mean() / np.sqrt(lik.size)
    assert q.log_conditional(Y, X[:, 0])[0] == pytest.approx(np.log(lik.mean()), abs=4.5 * se)


@pytest.mark.parametrize("poi,value", [("center", 0.3), ("offset", 1.1)])
def test_quadrature_conditional_needs_one_theta_per_observation(poi, value):
    # every row of Y is paired with its own theta; a single theta is used for all rows, and any
    # other mismatch of lengths is an error (it used to leave part of the result unset)
    m = Mossbauer(D_STAR, poi)
    q = MossbauerQuadrature(D_STAR, poi=poi, step_c=0.1, step_w=0.1, step_h=0.06)
    rng = np.random.default_rng(6)
    X = m.sample_prior(rng, 4)
    X[:, 0] = value
    Y = m.forward(X) + m.sample_noise(rng, 4)
    ref = q.log_conditional(Y, X[:, 0])
    assert np.isfinite(ref).all() and len(set(ref)) == 4
    for theta in (value, [value], np.full((4, 1), value)):
        assert np.array_equal(q.log_conditional(Y, theta), ref)
    for shape in (2, 3, 5, (2, 2)):
        with pytest.raises(ValueError, match="theta"):
            q.log_conditional(Y, np.full(shape, value))
    with pytest.raises(ValueError, match="theta"):
        q.log_conditional(Y[0], np.full(4, value))


def test_quadrature_conditional_is_for_center_and_offset_only():
    q = MossbauerQuadrature(D_STAR, step_c=0.1, step_w=0.1, step_h=0.06)
    for poi in ("width", "height"):
        with pytest.raises(NotImplementedError, match=poi):
            q.log_conditional(np.full((1, 3), 2.5), [0.0], poi=poi)


def test_quadrature_grid_is_converged():
    m = Mossbauer(D_STAR, "center")
    rng = np.random.default_rng(5)
    X = m.sample_prior(rng, 12)
    Y = m.forward(X) + m.sample_noise(rng, 12)
    a = MossbauerQuadrature(D_STAR)
    b = MossbauerQuadrature(D_STAR, step_c=0.025, step_w=0.025, step_h=0.015, span=7.5)
    assert np.abs(a.log_marginal(Y) - b.log_marginal(Y)).max() < 1e-6
    assert np.abs(a.log_conditional(Y, X[:, 0]) - b.log_conditional(Y, X[:, 0])).max() < 1e-6


def test_lmis_agrees_with_quadrature_on_the_same_outer_samples():
    m = Mossbauer(D_STAR, "center")
    q = MossbauerQuadrature(D_STAR, step_w=0.08, step_h=0.05)
    r = lmis(m, 800, 200, 200, np.random.default_rng(10), diagnostics=True)
    X, Y = r.diag["X"], r.diag["Y"]
    d_ml = r.log_ml - q.log_marginal(Y)
    d_cl = r.log_cl - q.log_conditional(Y, X[:, 0])
    assert abs(d_ml.mean()) < 0.01 and abs(d_cl.mean()) < 0.01
    assert np.median(np.abs(d_ml)) < 0.08 and np.median(np.abs(d_cl)) < 0.08


def test_focused_eig_at_origin_is_positive():
    # Regression test for the sd-for-variance bug of the conditional prior density: with
    # all three velocities at zero the focused EIG of 'center' is 0.103; the bugged code gave -0.25.
    m = Mossbauer((0.0, 0.0, 0.0), "center")
    est = run_replicates(partial(eig_task, model=m, method="lmis", N=600, M=60), 8, seed=2, procs=4,
                         quiet=True)[:, 0]
    assert est.mean() == pytest.approx(0.103, abs=0.03)


def test_lmis_and_nested_mc_agree_at_one_design():
    m = Mossbauer((-0.4, 0.0, 0.4), "center")          # moderately informative: prior MC still works
    a = run_replicates(partial(eig_task, model=m, method="lmis", N=600, M=60), 8, seed=4, procs=4, quiet=True)[:, 0]
    b = run_replicates(partial(eig_task, model=m, method="prior", N=600, M=4000), 8, seed=5, procs=4, quiet=True)[:, 0]
    sa, sb = summarize(a, 0.0), summarize(b, 0.0)
    assert abs(sa["mean"] - sb["mean"]) < 0.03 + 3 * np.hypot(sa["bias_se"], sb["bias_se"])


@pytest.mark.skipif(not fd.FIGURE_DATA.is_dir(), reason=f"no published figure data at {fd.FIGURE_DATA}")
def test_recovered_allocations_reproduce_stored_evaluation_counts():
    for dim, budgets in (("4d", fd.FIG7_BUDGETS_4D), ("8d", fd.FIG7_BUDGETS_8D)):
        pub = fd.published(f"linear-gaussian-fixed-ratio-convergence/data/fixed_budget_{dim}.csv")
        assert [fd.evals(*fd.alloc_fixed_ratio(n, 100)) for n in budgets] == pub[f"mis{dim}evals"].astype(int).tolist()
        assert [fd.evals(*fd.alloc_fixed_ratio(n, 0.01)) for n in budgets] == pub[f"prior{dim}evals"].astype(int).tolist()
    pub = fd.published("linear-gaussian-mse-vs-ratio/data/ratios_mis.csv")
    for j, r in enumerate(fd.FIG6_RATIOS):
        assert [2 * N * M for N, M in (fd.alloc_ratio_fig6(n, r) for n in fd.FIG6_BUDGETS)] == pub[f"x{j}"].astype(int).tolist()
    m21 = fd.published("mossbauer-convergence-2021-with-laplace/data/mossbauer_convergence.csv")
    m19 = fd.published("mossbauer-convergence-2019-as-submitted/data/mossbauer_convergence.csv")
    assert [fd.evals(N, M) for N, M in fd.FIG14_LMIS] == m21["mis_W"].astype(int).tolist()
    assert [fd.evals(N, M) for N, M in fd.FIG14_PRIOR] == m21["prior_W"].astype(int).tolist()
    assert [2 * N * M for N, M in fd.FIG14_LMIS] == m19["mis_W"].astype(int).tolist()
    assert [2 * N * M for N, M in fd.FIG14_PRIOR] == m19["prior_W"].astype(int).tolist()
