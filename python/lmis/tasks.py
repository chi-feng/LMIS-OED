"""Module-level task functions (picklable) used by the figure scripts with runner.run_replicates."""
from __future__ import annotations

import numpy as np

from .estimators import PRINTED, exact_inner, lmis, nmc_prior


def eig_task(rng, model, method: str, N: int, M: int = 0, opts=PRINTED, focused: bool = True):
    """One EIG estimate. Returns [estimate, mean number of reused components]."""
    if method == "prior":
        return np.array([nmc_prior(model, N, M, M, rng, focused=focused).eig, 0.0])
    if method == "exact":
        return np.array([exact_inner(model, N, rng, focused=focused).eig, 0.0])
    if method == "lmis":
        r = lmis(model, N, M, M, rng, opts, focused=focused)
        return np.array([r.eig, r.diag["ncomp_mean"]])
    raise ValueError(method)


def cess_task(rng, model, method: str, N: int, M: int, opts=PRINTED):
    """Customised effective sample sizes of one run: array [cESS_ML (N), cESS_CL (N)] flattened,
    in outer-loop order (outer samples sorted by decreasing prior density)."""
    if method == "prior":
        d = nmc_prior(model, N, M, M, rng, sort=True, diagnostics=True).diag
    else:
        d = lmis(model, N, M, M, rng, opts, diagnostics=True).diag
    return np.concatenate([d["cess_ml"], d["cess_cl"]])


def paired_task(rng, model, quad, N: int, M: int, opts=PRINTED):
    """LMIS estimate together with the exact-inner estimate on the same outer samples.

    Returns [U_hat, U_tilde, mean number of reused components], where U_tilde uses the exact
    marginal and conditional likelihoods (from `quad`) at the outer samples of this run. The
    difference U_hat - U_tilde has expectation equal to the bias of U_hat and a much smaller
    variance than U_hat itself.
    """
    r = lmis(model, N, M, M, rng, opts, diagnostics=True)
    X, Y = r.diag["X"], r.diag["Y"]
    u_tilde = float(np.mean(quad.log_conditional(Y, X[:, 0]) - quad.log_marginal(Y)))
    return np.array([r.eig, u_tilde, r.diag["ncomp"].mean()])


def lmis_variants_task(rng, model, N: int, M: int, variants, focused: bool = True, quad=None):
    """Compare LMIS option sets on the same outer samples.

    Pass a nonempty sequence of LMISOptions, such as a list or tuple. The first pass checks
    that all variants agree on `sort`. Sorting affects which noise draw goes with each sample.
    This check consumes a one-shot iterator, leaving no variants to estimate. For example,
    `iter([PRINTED])` gives [nan].

    Each variant restarts from the seed sequence of `rng`. The function leaves `rng` unchanged,
    so use a new generator for each independent replicate, as runner.run_replicates does.

    Returns [U_tilde, U_hat_1, ncomp_1, ...] with an EIG estimate and mean number of reused
    proposals per variant. U_tilde uses the same outer samples with closed-form inner integrals
    for LinearGaussian or quadrature for Mossbauer. For Mossbauer, pass `quad` as a dictionary
    of keyword arguments to mossbauer_quad.get_quadrature ({} for defaults). Without a
    reference, U_tilde is NaN. The reference follows the same `focused` setting as the variants.
    Average U_hat - U_tilde across replicates to estimate bias relative to that reference.
    """
    if len({opts.sort for opts in variants}) > 1:
        raise ValueError("variants that differ in `sort` do not share their outer samples")
    seed_seq = rng.bit_generator.seed_seq
    out = [np.nan]
    for k, opts in enumerate(variants):
        r = lmis(model, N, M, M, np.random.default_rng(seed_seq), opts, focused=focused,
                 diagnostics=True)
        if k == 0:
            X, Y = r.diag["X"], r.diag["Y"]
            if quad is not None:
                from .mossbauer_quad import get_quadrature
                q = get_quadrature(model.design, model.noise_sd, model.poi, **quad)
                lc = q.log_conditional(Y, X[:, 0]) if focused else model.log_lik(Y, model.forward(X))
                out[0] = float(np.mean(lc - q.log_marginal(Y)))
            elif hasattr(model, "log_marginal"):
                lc = (model.log_conditional(Y, X[:, :model.n_theta]) if focused
                      else model.log_lik(Y, model.forward(X)))
                out[0] = float(np.mean(lc - model.log_marginal(Y)))
        out += [r.eig, float(r.diag["ncomp"].mean())]
    return np.array(out)
