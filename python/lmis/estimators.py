"""Nested Monte Carlo estimators of the expected information gain (EIG).

The estimators use eq. (3.7) of the paper,

    U_hat(d) = (1/N) sum_i { log p_hat(y_i | theta_i, d) - log p_hat(y_i | d) }.

The methods differ in how they evaluate the inner integrals.

    nmc_prior      prior sampling
    lmis           layered multiple importance sampling (Algorithms 1 and 2). With prune="none",
                   single importance sampling estimates moments from the N prior draws alone.
    exact_inner    closed-form inner integrals for the linear-Gaussian model
    posterior_is   importance sampling from the exact linear-Gaussian posteriors (focused EIG)

`focused=True` estimates the EIG in theta by integrating out the nuisance parameters eta.
`focused=False` estimates joint EIG and evaluates the conditional likelihood directly.

For lmis and nmc_prior, each outer draw costs one forward evaluation plus M1 for the
marginal likelihood and M2 when sampling nuisance parameters.

Small exponentials can underflow to zero during ordinary LMIS runs. NumPy ignores underflow
by default. With np.seterr(under="raise"), these runs can raise FloatingPointError.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from math import inf, log

import numpy as np

from .linalg import (SupportError, cholesky_spd, ess_from_logw, logsumexp, neg_power,
                     pack_precision, quad_features, t_logconst)

__all__ = ["LMISOptions", "EIGResult", "nmc_prior", "lmis", "exact_inner", "posterior_is",
           "PRINTED", "ANCESTOR_QUIRKS", "ANCESTOR_2015", "SupportError"]


def _check_sizes(*sizes):
    if not all(isinstance(s, (int, np.integer)) and s >= 1 for s in sizes):
        raise ValueError("sample sizes must be integers >= 1")


def _eig(log_cl, log_ml):
    """The outer average of eq. (3.7).

    lmis and nmc_prior check each log likelihood ratio before averaging. The sum can
    overflow even when every term is finite. The final mean is unchecked.
    """
    terms = log_cl - log_ml
    bad = np.flatnonzero(~np.isfinite(terms))
    if bad.size:
        raise SupportError(f"outer sample {bad[0] + 1} of {terms.size}: "
                           "an inner estimate is zero or not a number")
    return float(np.mean(terms))


@dataclass(frozen=True)
class LMISOptions:
    """Options for Algorithms 1 and 2 of arXiv:1903.11187v1. The defaults add a covariance
    nugget and a cap on mixture size. The paper gives nu = 2.5 as an example after eq. (3.15).

    nu               degrees of freedom of the multivariate t biasing distributions.
    nugget           diagonal shift of the posterior covariance from Algorithm 2, applied before
                     forming both proposals in Algorithm 1. Set to zero to omit the shift.
    nugget_cond      extra diagonal shift of the conditional scale matrix only (default zero).
    singular         on Cholesky failure, "raise" raises SupportError and "jitter" retries with
                     increasing diagonal shifts.
    defensive        delta in [0, 1): every inner biasing distribution becomes
                     (1 - delta) t_nu + delta * prior   (q_cond: delta * p(eta | theta_i)).
                     delta = 0 is the algorithm as printed; delta > 0 is a defensive mixture,
                     for which the prior-to-proposal density ratio is at most 1/delta.
    sort             order the outer samples by decreasing prior density (section 3.4.3).
    prune            which earlier biasing distributions enter the mixture of iteration i:
                       "paper"    m with q_marg^(m)(x_i) > p(x_i)            (eq. 3.17, printed)
                       "ancestor" m with q_marg^(m)(x_i) > p(x_m)            (legacy pruning rule)
                       "all"      all candidates within the component cap
                       "none"     no reuse: single importance sampling
    max_components   cap on the number of mixture components, prior included. The candidates are
                     the earlier distributions with the largest q_marg^(m)(x_i); the prune test is
                     applied to those. Use a positive integer (1 disables reuse) or None for no cap.
    mixed_likelihood divide the N prior samples' likelihoods by their sum and leave the reused
                     samples' likelihoods unchanged, as in older versions of src/.
    cond             biasing distribution of the conditional likelihood:
                       "gaussian"  t_nu with the Gaussian-conditional moments (eq. 3.16, printed)
                       "t"         the exact conditional of q_marg (t with nu + n_theta d.o.f.)
                       "marginal"  the eta-marginal of q_marg
    weight_cutoff    positive log-weight gap below the maximum for skipping samples in the
                     moment estimates. If subtracting the cutoff leaves the maximum unchanged
                     after rounding, the filter can discard every draw. None and the log-domain
                     fallback both evaluate every sample.
    """
    nu: float = 2.5
    nugget: float = 1e-3
    nugget_cond: float = 0.0
    singular: str = "raise"
    defensive: float = 0.0
    sort: bool = True
    prune: str = "paper"
    max_components: int | None = 100
    mixed_likelihood: bool = False
    cond: str = "gaussian"
    weight_cutoff: float | None = 37.0

    def __post_init__(self):
        if self.prune not in ("paper", "ancestor", "all", "none"):
            raise ValueError(f"unknown prune rule {self.prune!r}")
        if self.cond not in ("gaussian", "t", "marginal"):
            raise ValueError(f"unknown cond rule {self.cond!r}")
        if self.singular not in ("raise", "jitter"):
            raise ValueError(f"unknown singular rule {self.singular!r}")
        if not 0.0 <= self.defensive < 1.0:
            raise ValueError("defensive must be in [0, 1)")
        # The comparisons are written so that NaN fails them.
        if not 0.0 < self.nu < inf:
            raise ValueError("nu must be positive and finite")
        if not (0.0 <= self.nugget < inf and 0.0 <= self.nugget_cond < inf):
            raise ValueError("nugget and nugget_cond must be >= 0 and finite")
        if self.max_components is not None and not (
                isinstance(self.max_components, (int, np.integer)) and self.max_components >= 1):
            raise ValueError("max_components must be an integer >= 1 (the prior is one component) or None")
        if self.weight_cutoff is not None and not self.weight_cutoff > 0.0:
            raise ValueError("weight_cutoff must be positive or None")


PRINTED = LMISOptions()
"""Default settings, including eq. (3.17) pruning, a 1e-3 nugget and a 100-component cap."""

ANCESTOR_QUIRKS = replace(PRINTED, prune="ancestor", mixed_likelihood=True)
"""With both efficiency quirks of the C++ in ../src/ before its fixes of December 2026."""

ANCESTOR_2015 = replace(ANCESTOR_QUIRKS, nugget_cond=1e-3)
"""An older version of the C++: both quirks, and the nugget added a second time to the
conditional scale matrix."""


@dataclass
class EIGResult:
    eig: float
    n_evals: int
    log_ml: np.ndarray
    log_cl: np.ndarray
    diag: dict = field(default_factory=dict)


# ----------------------------------------------------------------------------------------------
def _outer(model, N, rng, sort):
    X = model.sample_prior(rng, N)
    lp = model.log_prior(X)
    if sort:
        order = np.argsort(-lp, kind="stable")
        X, lp = X[order], lp[order]
    G = model.forward(X)
    Y = G + model.sample_noise(rng, N)
    return X, lp, G, Y


def nmc_prior(model, N: int, M1: int, M2: int, rng: np.random.Generator, focused: bool = True,
              sort: bool = False, diagnostics: bool = False, block: int = 200_000) -> EIGResult:
    """Nested Monte Carlo with the prior as biasing distribution (weights identically one).

    Every outer sample gets M1 fresh prior samples and, for focused EIG, M2 fresh draws of eta
    from p(eta | theta_i). `sort` orders the outer draws before adding observation noise.
    Raises SupportError for a non-finite log likelihood ratio at any outer sample.
    """
    _check_sizes(N, M1, M2)
    nt = model.n_theta
    X, _, G, Y = _outer(model, N, rng, sort)
    log_ml = np.empty(N)
    log_cl = np.empty(N)
    cess = np.full((N, 2), np.nan)
    B = max(1, block // max(M1, M2, 1))
    for s in range(0, N, B):
        b = min(B, N - s)
        g = model.forward(model.sample_prior(rng, b * M1)).reshape(b, M1, -1)
        ll = model.log_lik(Y[s:s + b, None, :], g)
        log_ml[s:s + b] = logsumexp(ll, axis=1) - log(M1)
        if diagnostics:
            cess[s:s + b, 0] = [ess_from_logw(r) for r in ll]
        if focused:
            eta = model.sample_prior_eta(rng, b * M2)
            xc = np.concatenate([np.repeat(X[s:s + b, :nt], M2, axis=0), eta], axis=1)
            ll = model.log_lik(Y[s:s + b, None, :], model.forward(xc).reshape(b, M2, -1))
            log_cl[s:s + b] = logsumexp(ll, axis=1) - log(M2)
            if diagnostics:
                cess[s:s + b, 1] = [ess_from_logw(r) for r in ll]
        else:
            log_cl[s:s + b] = model.log_lik(Y[s:s + b], G[s:s + b])
    n_evals = N * (1 + M1 + (M2 if focused else 0))
    diag = dict(cess_ml=cess[:, 0], cess_cl=cess[:, 1], X=X, Y=Y) if diagnostics else {}
    return EIGResult(_eig(log_cl, log_ml), n_evals, log_ml, log_cl, diag)


def exact_inner(model, N: int, rng: np.random.Generator, focused: bool = True) -> EIGResult:
    """Outer Monte Carlo with exact inner quantities (linear-Gaussian model).

    This is the limit of "exact" biasing: importance sampling from the normalised posterior is a
    zero-variance estimator of the marginal and conditional likelihoods, so the only error left
    is that of the outer sum, D_1 / N.
    """
    _check_sizes(N)
    X, _, G, Y = _outer(model, N, rng, False)
    log_ml = model.log_marginal(Y)
    log_cl = model.log_conditional(Y, X[:, :model.n_theta]) if focused else model.log_lik(Y, G)
    return EIGResult(float(np.mean(log_cl - log_ml)), N, log_ml, log_cl, {})


def posterior_is(model, N: int, M1: int, M2: int, rng: np.random.Generator) -> EIGResult:
    """Importance sampling from the exact Gaussian posteriors (linear-Gaussian model, focused)."""
    _check_sizes(N, M1, M2)
    nt, p = model.n_theta, model.dim
    X, _, G, Y = _outer(model, N, rng, False)
    S = model.posterior_cov()
    Ls = np.linalg.cholesky(S)
    Stt, Ste, See = S[:nt, :nt], S[:nt, nt:], S[nt:, nt:]
    A = np.linalg.solve(Stt, Ste)                      # (nt, ne)
    Sc = See - Ste.T @ A
    Lc = np.linalg.cholesky(Sc)
    means = model.posterior_mean(Y)
    log_ml = np.empty(N)
    log_cl = np.empty(N)
    for i in range(N):
        z = rng.standard_normal((M1, p))
        xs = means[i] + z @ Ls.T
        lq = -0.5 * p * log(2 * np.pi) - np.sum(np.log(np.diag(Ls))) - 0.5 * np.sum(z * z, axis=1)
        lw = model.log_lik(Y[i], model.forward(xs)) + model.log_prior(xs) - lq
        log_ml[i] = logsumexp(lw) - log(M1)
        cm = means[i, nt:] + (X[i, :nt] - means[i, :nt]) @ A
        z = rng.standard_normal((M2, p - nt))
        eta = cm + z @ Lc.T
        lq = (-0.5 * (p - nt) * log(2 * np.pi) - np.sum(np.log(np.diag(Lc)))
              - 0.5 * np.sum(z * z, axis=1))
        xc = np.concatenate([np.tile(X[i, :nt], (M2, 1)), eta], axis=1)
        lw = model.log_lik(Y[i], model.forward(xc)) + model.log_prior_eta(eta, X[i, :nt]) - lq
        log_cl[i] = logsumexp(lw) - log(M2)
    return EIGResult(float(np.mean(log_cl - log_ml)), N * (1 + M1 + M2), log_ml, log_cl, {})


# ----------------------------------------------------------------------------------------------
LOG_LINEAR_RANGE = (-680.0, 670.0, 640.0)
"""Limits on the minimum, maximum and spread of the logs checked by _in_linear_range.
Layer 1 sums mixture densities in linear scale within these limits. Outside them it uses
log-sum-exp for every sample. The C++ implementation checks the corresponding densities."""


def _in_linear_range(bound_pr, bound_q, lp, lfq, lognorm):
    """Whether the layer-1 weights of a mixture can be formed in linear scale (LOG_LINEAR_RANGE).

    bound_pr and bound_q bound the log weights of prior and reused samples. lp and lfq hold
    log p(x) and log(N p(x) + a_t t_own(x)), respectively. lognorm holds the log densities
    of the reused t distributions at their means.
    """
    bound_q = np.where(np.isnan(bound_q), -np.inf, bound_q)
    top = max(bound_pr.max(), bound_q.max())
    with np.errstate(invalid="ignore"):
        logs = np.concatenate([lp[np.exp(bound_pr - top) > 0.0], lfq[np.exp(bound_q - top) > 0.0],
                               lognorm])
    least, most, span = LOG_LINEAR_RANGE
    return bool(np.all((logs >= least) & (logs <= most))) and logs.max() - logs.min() <= span


def _log_domain_weights(pts, ll, lpp, mu, LinvT, lognorm, nu, log_a_pr, log_a_t, rows):
    """The log weights of Algorithm 2 with every density in the log domain,

        log lik(x) + log p(x) - log sum { a_pr p(x), a_t t_m(x) for m in J },

    at the points `pts` with log likelihoods `ll` and log prior densities `lpp`; `mu`, `LinvT`
    and `lognorm` describe the reused t distributions. The sum starts with the prior and adds
    the terms in ascending order of J, as in the C++ implementation.
    """
    e = 0.5 * (nu + pts.shape[1])
    out = np.empty(len(pts))
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        for s in range(0, len(pts), rows):
            x = pts[s:s + rows]
            terms = np.empty((len(mu) + 1, len(x)))
            terms[0] = log_a_pr + lpp[s:s + rows]
            for c in range(len(mu)):
                z = (x - mu[c]) @ LinvT[c]
                terms[c + 1] = log_a_t + (lognorm[c] - e * np.log1p(np.einsum("ja,ja->j", z, z) / nu))
            top = terms.max(axis=0)
            top[~np.isfinite(top)] = 0.0
            total = np.zeros(len(x))
            for term in terms:
                total += np.exp(term - top)
            out[s:s + rows] = ll[s:s + rows] + lpp[s:s + rows] - (np.log(total) + top)
    out[~np.isfinite(out)] = -np.inf      # likelihood zero, or a point at infinity
    return out


def _t_sample(rng, mean, chol, nu, n):
    scale = np.sqrt(nu / rng.chisquare(nu, n))
    return mean + scale[:, None] * (rng.standard_normal((n, mean.size)) @ chol.T)


def _t_logpdf(x, mean, chol, nu):
    z = np.linalg.solve(chol, (x - mean).T).T
    p = mean.size
    return (t_logconst(nu, p) - np.sum(np.log(np.diag(chol)))
            - 0.5 * (nu + p) * np.log1p(np.sum(z * z, axis=1) / nu))


def lmis(model, N: int, M1: int, M2: int, rng: np.random.Generator,
         opts: LMISOptions = PRINTED, focused: bool = True, diagnostics: bool = False,
         chunk: int = 400_000) -> EIGResult:
    """Layered multiple importance sampling estimate of the EIG (Algorithms 1 and 2).

    Layer 1 (biased, self-normalised): at outer iteration i the posterior mean and covariance for
    y_i are estimated by multiple importance sampling from the N prior samples and the M1-sample
    sets of the earlier marginal-likelihood biasing distributions selected by `opts.prune`,
    weighted with the balance heuristic (the samples are treated as one draw from the mixture
    q_post of eq. 3.18).
    Layer 2 (unbiased given layer 1): fresh samples from q_marg^(i) = t_nu(mean, cov + nugget I)
    and from q_cond^(i) give the marginal and conditional likelihood estimates.
    Raises SupportError on a failed factorisation (see `singular`) or a non-finite log
    likelihood ratio at the averaging step. Non-finite outer data can cause an earlier
    ValueError if no sample passes the weight cutoff.
    """
    _check_sizes(N, M1, M2)
    p, ny = model.dim, model.n_obs
    nt = model.n_theta if focused else p
    ne = p - nt
    nu, delta = opts.nu, opts.defensive
    nug_c = opts.nugget_cond
    cutoff = opts.weight_cutoff
    e_p = 0.5 * (nu + p)
    ct = t_logconst(nu, p)
    iu = np.triu_indices(p)
    eye_p = np.eye(p)
    kmax = None if opts.max_components is None else max(opts.max_components - 1, 0)

    X, lp, G, Y = _outer(model, N, rng, opts.sort)

    mu = np.empty((N, p))            # centres of q_marg^(m)
    LinvT = np.empty((N, p, p))      # (x - mu) @ LinvT = whitened residual
    logdet = np.empty(N)             # log det of the Cholesky factor
    Pq = np.empty((N, len(iu[0])))   # packed precision matrices
    Pm = np.empty((N, p, p))
    XM = np.empty((N, M1, p))        # samples of q_marg^(m), their model outputs,
    GM = np.empty((N, M1, ny))       # prior log densities and own t log densities
    lpM = np.empty((N, M1))
    ltM = np.empty((N, M1))
    lfM = np.empty((N, M1))          # log(N p + a_t t_own): numerators of the weight bounds
    log_a_t = log((1.0 - delta) * M1)

    log_ml = np.empty(N)
    log_cl = np.empty(N)
    ncomp = np.zeros(N, dtype=int)
    ess = np.empty(N)
    nkept = np.zeros(N, dtype=int)
    cess = np.full((N, 2), np.nan)

    for i in range(N):
        xi = X[i]
        ll_pr = model.log_lik(Y[i], G)                      # likelihood of y_i at all prior samples

        # ---- which earlier biasing distributions join the mixture ------------------------------
        J = np.empty(0, dtype=int)
        if i > 0 and opts.prune != "none" and kmax != 0:
            z = np.einsum("mb,mba->ma", xi - mu[:i], LinvT[:i])
            lq_i = ct - logdet[:i] - e_p * np.log1p(np.einsum("ma,ma->m", z, z) / nu)
            if kmax is None or i <= kmax:
                cand = np.arange(i)
            else:
                cand = np.sort(np.argpartition(-lq_i, kmax - 1)[:kmax])
            if opts.prune == "paper":
                J = cand[lq_i[cand] > lp[i]]
            elif opts.prune == "ancestor":
                J = cand[lq_i[cand] > lp[cand]]
            else:
                J = cand
        k = len(J)
        ncomp[i] = k

        # ---- layer 1: self-normalised multiple importance sampling of the posterior moments -----
        ll_w = ll_pr - logsumexp(ll_pr) if opts.mixed_likelihood else ll_pr
        if k == 0:
            # mixture = prior alone: weight proportional to the likelihood
            keep = slice(None) if cutoff is None else ll_w > ll_w.max() - cutoff
            lw, S = ll_w[keep], X[keep]
        else:
            a_pr = N + delta * k * M1          # L q_post = a_pr p + a_t sum_m t_m
            a_t = (1.0 - delta) * M1
            Xq = XM[J].reshape(k * M1, p)
            lpq = lpM[J].reshape(-1)
            llq = model.log_lik(Y[i], GM[J].reshape(k * M1, ny))
            lfq = lfM[J].reshape(-1)
            with np.errstate(invalid="ignore"):
                linear = _in_linear_range(ll_w - log(a_pr), llq + (lpq - lfq), lp, lfq, ct - logdet[J])
            V = mu[J] - xi
            PV = np.einsum("kab,kb->ka", Pm[J], V)
            coef = np.concatenate([Pq[J], -2.0 * PV, np.einsum("ka,ka->k", V, PV)[:, None]], axis=1)
            with np.errstate(over="ignore"):
                expc = np.exp(ct - logdet[J])
            rows = max(1, chunk // k)

            def log_weight(pts, ll, lpp):
                out = np.empty(len(pts))
                for s in range(0, len(pts), rows):
                    T = quad_features(pts[s:s + rows] - xi, iu) @ coef.T
                    np.maximum(T, 0.0, out=T)
                    T *= 1.0 / nu
                    T += 1.0
                    dens = neg_power(T, e_p) @ expc
                    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                        out[s:s + rows] = (ll[s:s + rows] + lpp[s:s + rows]
                                           - np.log(a_pr * np.exp(lpp[s:s + rows]) + a_t * dens))
                out[~np.isfinite(out)] = -np.inf
                return out

            if not linear:
                # densities outside the range of the linear form: every sample, in the log domain
                args = (mu[J], LinvT[J], ct - logdet[J], nu, log(a_pr), log_a_t, max(1, chunk // (k + 1)))
                lw = np.concatenate([_log_domain_weights(X, ll_w, lp, *args),
                                     _log_domain_weights(Xq, llq, lpq, *args)])
                S = np.concatenate([X, Xq])
            elif cutoff is None:
                lw = np.concatenate([log_weight(X, ll_w, lp), log_weight(Xq, llq, lpq)])
                S = np.concatenate([X, Xq])
            else:
                # Upper bounds on every log weight: q_post >= each of its own terms.
                with np.errstate(divide="ignore"):
                    ub_pr = ll_w - log(a_pr)
                    ub_q = llq + lpq - np.logaddexp(log(a_t) + ltM[J].reshape(-1), log(a_pr) + lpq)
                ub_q[np.isnan(ub_q)] = -np.inf
                top = max(ub_pr.max(), ub_q.max())
                s_pr = np.flatnonzero(ub_pr > top - cutoff)
                s_q = np.flatnonzero(ub_q > top - cutoff)
                lw_pr = log_weight(X[s_pr], ll_w[s_pr], lp[s_pr])
                lw_q = log_weight(Xq[s_q], llq[s_q], lpq[s_q])
                wmax = max(lw_pr.max(initial=-np.inf), lw_q.max(initial=-np.inf))
                if wmax < top:
                    # the bound was not attained: widen to everything within cutoff of the true max
                    e_pr = np.flatnonzero((ub_pr > wmax - cutoff) & (ub_pr <= top - cutoff))
                    e_q = np.flatnonzero((ub_q > wmax - cutoff) & (ub_q <= top - cutoff))
                    if len(e_pr):
                        lw_pr = np.concatenate([lw_pr, log_weight(X[e_pr], ll_w[e_pr], lp[e_pr])])
                        s_pr = np.concatenate([s_pr, e_pr])
                    if len(e_q):
                        lw_q = np.concatenate([lw_q, log_weight(Xq[e_q], llq[e_q], lpq[e_q])])
                        s_q = np.concatenate([s_q, e_q])
                lw = np.concatenate([lw_pr, lw_q])
                S = np.concatenate([X[s_pr], Xq[s_q]])
        w = np.exp(lw - lw.max())
        w /= w.sum()
        ess[i] = 1.0 / np.sum(w * w)
        nkept[i] = len(w)
        m = w @ S
        D = S - m
        C = (D * w[:, None]).T @ D + opts.nugget * eye_p

        # ---- layer 2a: marginal likelihood with q_marg = t_nu(m, C) (+ defensive component) ----
        Lc = cholesky_spd(C, opts.singular)
        if opts.singular == "jitter":
            C = Lc @ Lc.T                # the matrix actually used, including any jitter
        Li = np.linalg.inv(Lc)
        mu[i], LinvT[i], logdet[i] = m, Li.T, np.sum(np.log(np.diag(Lc)))
        Pm[i] = Li.T @ Li
        Pq[i] = pack_precision(Pm[i], iu)
        xs = _t_sample(rng, m, Lc, nu, M1)
        if delta > 0.0:
            from_prior = rng.random(M1) < delta
            xs[from_prior] = model.sample_prior(rng, int(from_prior.sum()))
        zz = (xs - m) @ Li.T
        lt = ct - logdet[i] - e_p * np.log1p(np.einsum("ja,ja->j", zz, zz) / nu)
        lps = model.log_prior(xs)
        gs = model.forward(xs)
        XM[i], GM[i], lpM[i], ltM[i] = xs, gs, lps, lt
        lfM[i] = np.logaddexp(log(N) + lps, log_a_t + lt)
        lq = lt if delta == 0.0 else np.logaddexp(np.log1p(-delta) + lt, log(delta) + lps)
        lw_ml = model.log_lik(Y[i], gs) + lps - lq
        log_ml[i] = logsumexp(lw_ml) - log(M1)

        # ---- layer 2b: conditional likelihood with q_cond --------------------------------------
        if ne == 0:
            log_cl[i] = ll_pr[i]
            lw_cl = None
        else:
            th = xi[:nt]
            Ctt, Cte, Cee = C[:nt, :nt], C[:nt, nt:], C[nt:, nt:]
            if opts.cond == "marginal":
                cm, scale, nu_c = m[nt:], Cee, nu
            else:
                A = np.linalg.solve(Ctt, Cte)                    # (nt, ne)
                r = th - m[:nt]
                cm = m[nt:] + r @ A
                scale = Cee - Cte.T @ A
                nu_c = nu
                if opts.cond == "t":
                    dq = float(r @ np.linalg.solve(Ctt, r))
                    scale = scale * (nu + dq) / (nu + nt)
                    nu_c = nu + nt
            Lcc = cholesky_spd(scale + nug_c * np.eye(ne), opts.singular)
            eta = _t_sample(rng, cm, Lcc, nu_c, M2)
            if delta > 0.0:
                from_prior = rng.random(M2) < delta
                eta[from_prior] = model.sample_prior_eta(rng, int(from_prior.sum()), th)
            ltc = _t_logpdf(eta, cm, Lcc, nu_c)
            lpe = model.log_prior_eta(eta, th)
            lqc = ltc if delta == 0.0 else np.logaddexp(np.log1p(-delta) + ltc, log(delta) + lpe)
            xc = np.concatenate([np.broadcast_to(th, (M2, nt)), eta], axis=1)
            lw_cl = model.log_lik(Y[i], model.forward(xc)) + lpe - lqc
            log_cl[i] = logsumexp(lw_cl) - log(M2)

        if diagnostics:
            cess[i, 0] = ess_from_logw(lw_ml)
            if lw_cl is not None:
                cess[i, 1] = ess_from_logw(lw_cl)

    n_evals = N * (1 + M1 + (M2 if ne else 0))
    diag = {}
    if diagnostics:
        diag = dict(ncomp=ncomp, ess=ess, nkept=nkept, cess_ml=cess[:, 0], cess_cl=cess[:, 1],
                    X=X, Y=Y, mu=mu)
    else:
        diag = dict(ncomp_mean=float(ncomp.mean()))
    return EIGResult(_eig(log_cl, log_ml), n_evals, log_ml, log_cl, diag)
