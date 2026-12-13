"""Small numerical helpers shared by the estimators.

Everything here is deterministic and has no side effects.
"""
from __future__ import annotations

from math import lgamma, log, pi

import numpy as np

LOG2PI = log(2.0 * pi)


class SupportError(RuntimeError):
    """Raised when a biasing distribution would have no density (singular scale matrix).

    This is the support condition of the paper made explicit: a multivariate t (or normal)
    with a scale matrix that is not positive definite does not dominate the integrand, so the
    inner importance sampling estimators are not defined.

    Also raised when an inner estimate comes out zero or not a number, because no inner sample
    had positive likelihood: its logarithm, and with it the estimate of the EIG, does not exist.
    """


def logsumexp(a: np.ndarray, axis=None) -> np.ndarray | float:
    """log(sum(exp(a))) without overflow; returns -inf if every entry is -inf."""
    a = np.asarray(a, dtype=float)
    m = np.max(a, axis=axis, keepdims=True)
    m = np.where(np.isfinite(m), m, 0.0)
    with np.errstate(divide="ignore"):
        out = np.log(np.sum(np.exp(a - m), axis=axis, keepdims=True)) + m
    if axis is None:
        return float(out.reshape(()))
    return np.squeeze(out, axis=axis)


def ess_from_logw(logw: np.ndarray) -> float:
    """Effective sample size (sum w)^2 / sum w^2 of unnormalised log weights."""
    m = np.max(logw)
    if not np.isfinite(m):
        return 0.0
    w = np.exp(logw - m)
    return float(w.sum() ** 2 / np.sum(w * w))


def cholesky_spd(C: np.ndarray, singular: str = "raise") -> np.ndarray:
    """Lower Cholesky factor of a symmetric matrix.

    singular="raise":  a matrix that is not numerically positive definite raises SupportError.
    singular="jitter": the smallest sufficient multiple of the identity is added first
                       (starting at 1e-12 of the mean diagonal, or 1e-24 if the matrix is zero,
                       times ten until it works). This is a numerical floor, not a nugget: the
                       resulting distribution can be absurdly narrow.
    """
    C = 0.5 * (C + C.T)
    if not np.all(np.isfinite(C)):
        raise SupportError("scale matrix has non-finite entries")
    try:
        return np.linalg.cholesky(C)
    except np.linalg.LinAlgError:
        if singular != "jitter":
            raise SupportError(
                "scale matrix is not positive definite; use a nugget > 0 or singular='jitter'"
            ) from None
    p = C.shape[0]
    scale = max(float(np.trace(C)) / p, 1e-12)
    jit = 1e-12 * scale
    for _ in range(40):
        try:
            return np.linalg.cholesky(C + jit * np.eye(p))
        except np.linalg.LinAlgError:
            jit *= 10.0
    raise SupportError("scale matrix could not be regularised")


def t_logconst(nu: float, p: int) -> float:
    """Normalising constant of the p-variate t_nu density, without the determinant term."""
    return lgamma(0.5 * (nu + p)) - lgamma(0.5 * nu) - 0.5 * p * log(nu * pi)


def neg_power(t: np.ndarray, e: float) -> np.ndarray:
    """t ** (-e) for t >= 1.

    When 4e is an integer (true for nu = 2.5 in any dimension) the power is built from
    multiplications and square roots, which is several times faster than a general pow.
    The input array is not modified.
    """
    q = 4.0 * e
    qi = int(round(q))
    if abs(q - qi) > 1e-12 or qi > 200:
        return np.power(t, -e)
    n, r = divmod(qi, 4)
    out = np.ones_like(t) if n == 0 else t.copy()
    for _ in range(n - 1):
        out *= t
    if r:
        s = np.sqrt(t)
        if r == 2:
            out *= s
        else:
            s4 = np.sqrt(s)
            if r == 3:
                s4 *= s
            out *= s4
    np.reciprocal(out, out=out)
    return out


def quad_features(u: np.ndarray, iu: tuple[np.ndarray, np.ndarray]) -> np.ndarray:
    """Feature matrix [u_a u_b (a <= b), u, 1] so that a Mahalanobis distance is one matrix product."""
    n, p = u.shape
    nq = len(iu[0])
    phi = np.empty((n, nq + p + 1))
    np.multiply(u[:, iu[0]], u[:, iu[1]], out=phi[:, :nq])
    phi[:, nq:nq + p] = u
    phi[:, -1] = 1.0
    return phi


def pack_precision(P: np.ndarray, iu: tuple[np.ndarray, np.ndarray]) -> np.ndarray:
    """Coefficients of the quadratic terms of x' P x in the feature basis of quad_features."""
    c = P[..., iu[0], iu[1]].copy()
    off = iu[0] != iu[1]
    c[..., off] *= 2.0
    return c
