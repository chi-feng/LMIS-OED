"""Writes tests/data/reference.txt: the numbers the C++ tests are checked against.

Run from cpp-2026/ with NumPy and SciPy installed (see ../python/README.md).

    PYTHONDONTWRITEBYTECODE=1 python3 tests/make_reference.py

Two kinds of records (one per line, whitespace separated, floats with 17 significant digits):

    vec <name> <n> <values...>
        a named vector: input or expected output of a deterministic building block.

    tape <id> / draw n <count> <values...> / draw c <dof> <count> <values...> / draw u <count> <values...>
        a recorded random stream: every standard normal (n), chi-square (c) and uniform (u)
        number that numpy's generator handed to the estimator, in the order it was asked for.

    case <name> / model ... / run <lmis|prior> <focused|joint> N M1 M2 / options <set> [key=value...]
    / use_tape <id> / expect <quantity> <n> <values...>
        one replay of the tape, with expected values or an expected SupportError.
        By default tests/naive_lmis.py supplies eig, log_ml, log_cl and mu for Algorithms 1
        and 2. lmis.estimators.lmis supplies the other diagnostics and handles cases with
        literal=False. It runs with weight_cutoff=None. Prior cases use nmc_prior.
"""
import os
import sys
from dataclasses import replace

import numpy as np
from scipy.special import gammaln, logsumexp
from scipy.stats import multivariate_normal, multivariate_t

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.normpath(os.path.join(HERE, "..", "..", "python"))
sys.path.insert(0, CODE)
sys.path.insert(0, os.path.join(CODE, "tests"))

from lmis import PRINTED, LinearGaussian, Mossbauer, SupportError, lmis, nmc_prior  # noqa: E402
from lmis.linalg import ess_from_logw  # noqa: E402
from naive_lmis import naive_lmis  # noqa: E402

np.seterr(all="ignore")
OUT = []


def fmt(values):
    return " ".join(repr(float(v)) for v in np.ravel(values))


def vec(name, values):
    values = np.ravel(np.asarray(values, dtype=float))
    OUT.append(f"vec {name} {values.size} {fmt(values)}")


# ---- random streams -----------------------------------------------------------------------------
class Recorder:
    """A numpy Generator that writes down every number it hands out."""

    def __init__(self, seed):
        self.rng = np.random.default_rng(seed)
        self.calls = []

    def _keep(self, kind, dof, values):
        flat = np.ravel(values).copy()
        if flat.size:
            self.calls.append((kind, dof, flat))
        return values

    def standard_normal(self, size=None):
        return self._keep("n", None, self.rng.standard_normal(size))

    def chisquare(self, df, size=None):
        return self._keep("c", float(df), self.rng.chisquare(df, size))

    def random(self, size=None):
        return self._keep("u", None, self.rng.random(size))


class Replayer:
    """Hands the recorded numbers out again and checks that they are asked for in the same order."""

    def __init__(self, calls):
        self.calls, self.pos = calls, 0

    def _next(self, kind, dof, size):
        shape = (size,) if np.isscalar(size) else tuple(size)
        if int(np.prod(shape)) == 0:
            return np.empty(shape)
        k, d, values = self.calls[self.pos]
        assert k == kind and d == dof and values.size == int(np.prod(shape)), "stream consumed differently"
        self.pos += 1
        return values.reshape(shape).copy()

    def standard_normal(self, size=None):
        return self._next("n", None, size)

    def chisquare(self, df, size=None):
        return self._next("c", float(df), size)

    def random(self, size=None):
        return self._next("u", None, size)


TAPES = {}


def tape_id(calls):
    """Identical streams are stored once."""
    key = tuple((k, d, v.tobytes()) for k, d, v in calls)
    if key not in TAPES:
        TAPES[key] = f"t{len(TAPES)}"
        OUT.append(f"tape {TAPES[key]}")
        for k, d, v in calls:
            OUT.append(f"draw c {d!r} {v.size} {fmt(v)}" if k == "c" else f"draw {k} {v.size} {fmt(v)}")
    return TAPES[key]


# ---- end-to-end cases ---------------------------------------------------------------------------
def model_line(model):
    if isinstance(model, LinearGaussian):
        return f"model linear {model.dim} {model.d!r} {model.k!r} {model.noise_sd!r} {model.n_theta}"
    return f"model mossbauer {model.poi} {model.noise_sd!r} {model.design.size} {fmt(model.design)}"


def option_text(kw):
    def text(v):
        return {True: "true", False: "false", None: "none"}.get(v, v) if isinstance(v, (bool, type(None))) else str(v)
    return " ".join(f"{k}={text(v)}" for k, v in kw.items())


def lmis_case(name, model, kw, focused=True, N=20, M=5, seed=42, literal=True):
    """kw are LMISOptions fields. literal=False: the switch is not in naive_lmis (sort, singular);
    the reference is then the optimised Python alone."""
    opts = replace(PRINTED, weight_cutoff=None, **kw)
    rec = Recorder(seed)
    if literal:
        eig, log_ml, log_cl, mu = naive_lmis(model, N, M, M, rec, focused=focused, **kw)
        fast = lmis(model, N, M, M, Replayer(rec.calls), opts, focused=focused, diagnostics=True)
        assert abs(fast.eig - eig) < 1e-10 and np.allclose(fast.diag["mu"], mu, rtol=1e-9, atol=1e-9), name
    else:
        try:
            fast = lmis(model, N, M, M, rec, opts, focused=focused, diagnostics=True)
        except SupportError:
            fast = None
        else:
            eig, log_ml, log_cl, mu = fast.eig, fast.log_ml, fast.log_cl, fast.diag["mu"]
    OUT.append(f"case {name}")
    OUT.append(model_line(model))
    OUT.append(f"run lmis {'focused' if focused else 'joint'} {N} {M} {M}")
    OUT.append(f"options printed {option_text(kw)}")
    OUT.append(f"use_tape {tape_id(rec.calls)}")
    if fast is None:   # the support condition fails: the C++ must refuse too
        OUT.append("expect support_error 1 1.0")
        print(f"{name:34s} SupportError after {sum(v.size for _, _, v in rec.calls)} draws")
        return
    d = fast.diag
    for key, values in (("eig", [eig]), ("log_ml", log_ml), ("log_cl", log_cl), ("mu", mu), ("ess", d["ess"]),
                        ("components", d["ncomp"]), ("cess_ml", d["cess_ml"])):
        OUT.append(f"expect {key} {np.size(values)} {fmt(values)}")
    if focused:
        OUT.append(f"expect cess_cl {N} {fmt(d['cess_cl'])}")
    print(f"{name:34s} eig {eig:+.6f}  components: mean {d['ncomp'].mean():5.2f} max {d['ncomp'].max():2d}")


def prior_case(name, model, focused, N=20, M=5, seed=43):
    rec = Recorder(seed)
    # block=M makes nmc_prior draw the inner samples one outer sample at a time, as the C++ does
    r = nmc_prior(model, N, M, M, rec, focused=focused, diagnostics=True, block=M)
    OUT.append(f"case {name}")
    OUT.append(model_line(model))
    OUT.append(f"run prior {'focused' if focused else 'joint'} {N} {M} {M}")
    OUT.append("options printed")
    OUT.append(f"use_tape {tape_id(rec.calls)}")
    for key, values in (("eig", [r.eig]), ("log_ml", r.log_ml), ("log_cl", r.log_cl), ("cess_ml", r.diag["cess_ml"])):
        OUT.append(f"expect {key} {np.size(values)} {fmt(values)}")
    if focused:
        OUT.append(f"expect cess_cl {N} {fmt(r.diag['cess_cl'])}")
    print(f"{name:34s} eig {r.eig:+.6f}")


VARIANTS = {
    "printed": {},
    "quirk_2a": dict(mixed_likelihood=True),
    "quirk_2b": dict(prune="ancestor"),
    "quirks": dict(mixed_likelihood=True, prune="ancestor"),
    "ancestor_2015": dict(mixed_likelihood=True, prune="ancestor", nugget_cond=1e-3),
    "nugget_twice": dict(nugget_cond=1e-3),
    "all_components": dict(prune="all"),
    "single_is": dict(prune="none"),
    "cap_3": dict(max_components=3),
    "all_cap_4": dict(prune="all", max_components=4),
    "no_cap": dict(max_components=None),
    "defensive": dict(defensive=0.1),
    "defensive_quirks": dict(defensive=0.3, mixed_likelihood=True, prune="ancestor"),
    "cond_t": dict(cond="t"),
    "cond_marginal": dict(cond="marginal"),
    "nu_4": dict(nu=4.0),
    "nu_3.7": dict(nu=3.7),
    "nugget_1e-2": dict(nugget=1e-2),
}


def cases():
    lg4, moss = LinearGaussian(4, 0.8), Mossbauer((-1.3, 0, 1.3), "center")
    for tag, model in (("lg4", lg4), ("moss", moss)):
        for name, kw in VARIANTS.items():
            lmis_case(f"{tag}_{name}", model, kw)
        lmis_case(f"{tag}_joint", model, {}, focused=False)
        lmis_case(f"{tag}_no_sort", model, dict(sort=False), literal=False)
        prior_case(f"{tag}_prior", model, True)
        prior_case(f"{tag}_prior_joint", model, False)
    # No nugget. For this stream the weighted covariance becomes singular and the Python raises
    # SupportError; the C++ must refuse too. (No comparison of numbers is possible without a
    # nugget: where the run goes through, the covariance of an outer sample whose weight sits on
    # one point is rounding noise, and the Python itself gives a number or an error depending on
    # its weight cut-off. Seen with the Mossbauer model and this seed.)
    lmis_case("lg4_no_nugget", lg4, dict(nugget=0.0), literal=False)
    # tiny noise: the weighted covariance collapses and the numerical floor of singular=jitter acts
    lmis_case("lg4_tiny_noise_jitter", LinearGaussian(4, 0.8, noise_sd=1e-3), dict(nugget=0.0, singular="jitter"),
              literal=False)
    lmis_case("lg8_printed", LinearGaussian(8, 0.8), {}, N=24, M=6)
    lmis_case("lg3_two_theta_cond_t", LinearGaussian(3, 0.3, n_theta=2), dict(cond="t"), N=24, M=6)
    lmis_case("moss_offset_printed", Mossbauer((-0.5, 0.2, 2.0), "offset"), {})
    lmis_case("moss_width_quirks", Mossbauer((-1.3, 0, 1.3), "width"), VARIANTS["quirks"])
    # larger runs, in which many earlier distributions are reused and the cap binds
    for name in ("printed", "quirks", "all_components"):
        lmis_case(f"lg4_larger_{name}", lg4, VARIANTS[name], N=60, M=8, seed=7)
        lmis_case(f"moss_larger_{name}", moss, VARIANTS[name], N=60, M=8, seed=7)
    lmis_case("lg4_larger_defensive", lg4, VARIANTS["defensive"], N=60, M=8, seed=7)
    lmis_case("lg4_larger_all_cap_10", lg4, dict(prune="all", max_components=10), N=60, M=8, seed=7)


# ---- deterministic building blocks --------------------------------------------------------------
def blocks():
    rng = np.random.default_rng(2026)
    # multivariate t: log density, and the constant
    for tag, p, nu in (("a", 3, 2.5), ("b", 4, 2.5), ("c", 4, 4.0), ("d", 5, 3.7), ("e", 1, 0.8), ("f", 2, 3.0)):
        A = rng.standard_normal((p, p))
        S = A @ A.T + 0.1 * np.eye(p)
        mean = rng.standard_normal(p)
        x = mean + 3.0 * rng.standard_normal((40, p))
        x[:3] *= 50.0                                      # a few points far in the tails
        vec(f"t_{tag}.nu", [nu])
        vec(f"t_{tag}.mean", mean)
        vec(f"t_{tag}.scale", S)
        vec(f"t_{tag}.x", x)
        vec(f"t_{tag}.logpdf", np.atleast_1d(multivariate_t(mean, S, df=nu).logpdf(x)))
        vec(f"t_{tag}.logconst", [gammaln(0.5 * (nu + p)) - gammaln(0.5 * nu) - 0.5 * p * np.log(nu * np.pi)])
    # log-sum-exp, log-add-exp, effective sample size
    for tag, a in (("a", rng.standard_normal(30) * 5), ("b", np.array([-np.inf, -3.0, 700.0, 710.0, -np.inf])),
                   ("c", np.array([-1e4, -1e4 - 1.0, -1e4 - 30.0])), ("d", np.array([-np.inf, -np.inf]))):
        vec(f"lse_{tag}.in", a)
        vec(f"lse_{tag}.out", [logsumexp(a)])
        vec(f"lse_{tag}.ess", [ess_from_logw(a)])
    pairs = np.array([[0.0, 0.0], [-1.0, 3.0], [-800.0, -802.5], [5.0, -np.inf], [-np.inf, -np.inf]])
    vec("logaddexp.in", pairs)
    vec("logaddexp.out", np.logaddexp(pairs[:, 0], pairs[:, 1]))
    # weighted moments of points stored coordinate-wise
    x = rng.standard_normal((57, 4)) * np.array([1.0, 0.1, 5.0, 2.0]) + np.array([0.0, 3.0, -2.0, 10.0])
    w = rng.random(57) ** 4
    w /= w.sum()
    m = w @ x
    vec("moments.x", x.T)                                  # coordinate-wise
    vec("moments.w", w)
    vec("moments.mean", m)
    vec("moments.cov", (x - m).T @ ((x - m) * w[:, None]))
    # Gaussian conditional (eq. 3.16) for one and two leading entries
    for tag, p, nt in (("a", 4, 1), ("b", 5, 2)):
        A = rng.standard_normal((p, p))
        C = A @ A.T + 0.05 * np.eye(p)
        mean, theta = rng.standard_normal(p), rng.standard_normal(nt)
        r = theta - mean[:nt]
        sol = np.linalg.solve(C[:nt, :nt], C[:nt, nt:])
        vec(f"cond_{tag}.mean_in", mean)
        vec(f"cond_{tag}.cov_in", C)
        vec(f"cond_{tag}.theta", theta)
        vec(f"cond_{tag}.mean", mean[nt:] + r @ sol)
        vec(f"cond_{tag}.cov", C[nt:, nt:] - C[:nt, nt:].T @ sol)
        vec(f"cond_{tag}.dist2", [r @ np.linalg.solve(C[:nt, :nt], r)])
    # linear-Gaussian closed forms
    for n, d, nt in ((2, 0.5, 1), (4, 0.8, 1), (4, 0.3, 2), (8, 0.8, 1)):
        model = LinearGaussian(n, d, n_theta=nt)
        tag = f"lg_{n}_{d}_{nt}"
        y, x = rng.standard_normal((5, n)) * 3, rng.standard_normal((5, n))
        vec(f"{tag}.eig", [model.eig_joint(), model.eig_focused()])
        vec(f"{tag}.posterior_cov", model.posterior_cov())
        vec(f"{tag}.y", y)
        vec(f"{tag}.x", x)
        vec(f"{tag}.forward", model.forward(x))
        vec(f"{tag}.log_marginal", model.log_marginal(y))
        vec(f"{tag}.log_conditional", model.log_conditional(y, x[:, :nt]))
        vec(f"{tag}.log_lik", model.log_lik(y, model.forward(x)))
        vec(f"{tag}.log_prior", model.log_prior(x))
        vec(f"{tag}.log_prior_eta", model.log_prior_eta(x[:, nt:]))
    # Mossbauer model, for each parameter of interest
    for poi in Mossbauer.PARAMS:
        model = Mossbauer((-1.3, 0.4, 2.1), poi)
        x = model.prior_mean + model.prior_sd * rng.standard_normal((6, 4))
        x[5] = 800.0                                        # exp() overflows: likelihood zero
        y = model.forward(x[:5]) + 0.1 * rng.standard_normal((5, 3))
        tag = f"moss_{poi}"
        vec(f"{tag}.prior_mean", model.prior_mean)
        vec(f"{tag}.prior_sd", model.prior_sd)
        vec(f"{tag}.x", x)
        vec(f"{tag}.forward", model.forward(x[:5]))
        vec(f"{tag}.y", y)
        vec(f"{tag}.log_lik", np.append(model.log_lik(y, model.forward(x[:5])), model.log_lik(y[0], model.forward(x[5]))))
        vec(f"{tag}.log_prior", model.log_prior(x[:5]))
        vec(f"{tag}.log_prior_eta", model.log_prior_eta(x[:5, 1:]))
    # independent check of the prior density formula
    model = LinearGaussian(4, 0.8)
    x = rng.standard_normal((3, 4))
    assert np.allclose(model.log_prior(x), multivariate_normal(np.zeros(4), np.eye(4)).logpdf(x))


if __name__ == "__main__":
    blocks()
    cases()
    path = os.path.join(HERE, "data", "reference.txt")
    with open(path, "w") as f:
        f.write("# Written by tests/make_reference.py from ../python (numpy %s). Do not edit.\n" % np.__version__)
        f.write("\n".join(OUT) + "\n")
    print(f"{path}: {len(OUT)} records, {len(TAPES)} tapes, {os.path.getsize(path) / 1024:.0f} kB")
