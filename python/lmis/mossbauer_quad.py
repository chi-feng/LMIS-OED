"""Deterministic quadrature for the inner integrals of the Mossbauer model.

Used to build a reference value of the expected information gain that does not involve
importance sampling at all (the manuscript's reference was itself an LMIS estimate):

    U(d) = E_{theta, eta, y} [ log p(y | theta, d) - log p(y | d) ],

outer expectation by plain Monte Carlo over the model, inner integrals by quadrature.

How the integrals are done. With L_j(c, w) = w^2 / (w^2 + (c - d_j)^2) the model is
y_j = o - h L_j + eps_j, linear in the offset o and the height h.

* Offset: for fixed (c, w, h) the likelihood is Gaussian in o with mean abar = mean_j(y_j + h L_j)
  and standard deviation sigma / sqrt(n). Integrating it against the log-normal prior of o gives
  a function F(abar) of one variable, tabulated once (trapezoid rule in log o) and interpolated.
* The trapezoid rule integrates over center, log width and log height on uniform grids.
  test_quadrature_grid_is_converged compares the marginal and conditional log likelihoods
  after halving all three spacings and widening the span from 6.5 to 7.5 prior standard deviations.

Nothing here is specific to a parameter of interest except `log_conditional`.
"""
from __future__ import annotations

from math import log, pi

import numpy as np

from .linalg import LOG2PI, logsumexp
from .models import Mossbauer

_MU = Mossbauer.PRIOR_MEAN
_SD = Mossbauer.PRIOR_SD


def _grid(mean, sd, step, span):
    n = int(np.ceil(span * sd / step))
    x = mean + step * np.arange(-n, n + 1)
    logw = log(step) - 0.5 * ((x - mean) / sd) ** 2 - 0.5 * LOG2PI - log(sd)
    return x, logw


class MossbauerQuadrature:
    def __init__(self, design=(-1.3, 0.0, 1.3), noise_sd: float = 0.1, poi: str = "center",
                 step_c: float = 0.05, step_w: float = 0.05, step_h: float = 0.03,
                 span: float = 6.5):
        self.design = np.atleast_1d(np.asarray(design, dtype=float))
        self.n = n = self.design.size
        self.s = s = float(noise_sd)
        self.poi = poi
        self.c, self.lwc = _grid(_MU[0], _SD[0], step_c, span)
        self.lw, self.lww = _grid(_MU[1], _SD[1], step_w, span)
        self.lh, self.lwh = _grid(_MU[2], _SD[2], step_h, span)
        self.h = np.exp(self.lh)
        self.w2 = np.exp(2.0 * self.lw)
        # Lorentzian on the (center, log width) grid
        L = self.w2[None, :, None] / (self.w2[None, :, None]
                                      + (self.c[:, None, None] - self.design) ** 2)
        self.L = L.reshape(-1, n)                               # (nc*nw, n)
        self.Lbar = self.L.mean(axis=1)
        self.Lt = self.L - self.Lbar[:, None]
        self.B = np.sum(self.Lt**2, axis=1)
        self.L2 = np.sum(self.L**2, axis=1)
        self.lw_cw = (self.lwc[:, None] + self.lww[None, :]).reshape(-1)
        self.logK = -0.5 * n * log(2 * pi * s * s) + 0.5 * log(2 * pi * s * s / n)
        self.logK0 = -0.5 * n * log(2 * pi * s * s)
        self._build_offset_table(span)

    # ---- offset integrated out analytically-by-table ---------------------------------------
    def _build_offset_table(self, span):
        sn = self.s / np.sqrt(self.n)
        lo_min, lo_max = _MU[3] - span * _SD[3], _MU[3] + span * _SD[3]
        step_lo = sn / (4.0 * np.exp(lo_max))
        lo = np.arange(lo_min, lo_max + step_lo, step_lo)
        lw_lo = log(step_lo) - 0.5 * ((lo - _MU[3]) / _SD[3]) ** 2 - 0.5 * LOG2PI - log(_SD[3])
        o = np.exp(lo)
        self.t_step = sn / 200.0
        self.t_min = o[0] - 9.0 * sn
        t = np.arange(self.t_min, o[-1] + 9.0 * sn, self.t_step)
        logF = np.empty(t.size)
        for a in range(0, t.size, 2000):
            z = (t[a:a + 2000, None] - o[None, :]) / sn
            logF[a:a + 2000] = logsumexp(lw_lo[None, :] - 0.5 * z * z, axis=1)
        self.t_logF = logF - 0.5 * LOG2PI - log(sn)
        self.t_n = t.size

    def log_F(self, abar: np.ndarray) -> np.ndarray:
        """log of E_o[ N(abar; o, sigma^2 / n) ] under the log-normal prior of the offset."""
        u = (abar - self.t_min) / self.t_step
        i0 = np.floor(u).astype(np.int64)
        ok = (i0 >= 0) & (i0 < self.t_n - 1)
        i0 = np.clip(i0, 0, self.t_n - 2)
        f = u - i0
        val = self.t_logF[i0] * (1.0 - f) + self.t_logF[i0 + 1] * f
        return np.where(ok, val, -1e4)

    # ---- the integrals ---------------------------------------------------------------------
    def log_marginal(self, Y: np.ndarray) -> np.ndarray:
        """log p(y | d) for each row of Y."""
        Y = np.atleast_2d(Y)
        out = np.empty(len(Y))
        h, h2 = self.h[None, :], (self.h**2)[None, :]
        c2 = -0.5 / self.s**2
        lw_all = self.lw_cw[:, None] + self.lwh[None, :]
        hLbar = self.Lbar[:, None] * h
        h2B = self.B[:, None] * h2
        for i, y in enumerate(Y):
            ybar = y.mean()
            yt = y - ybar
            A = self.Lt @ yt
            E = c2 * (yt @ yt + 2.0 * A[:, None] * h + h2B) + self.log_F(ybar + hLbar) + lw_all
            out[i] = self.logK + logsumexp(E)
        return out

    def log_conditional(self, Y: np.ndarray, theta: np.ndarray, poi: str | None = None) -> np.ndarray:
        """log p(y | theta, d) for each row of Y and matching theta, for the parameters of
        interest "center" (theta is the center itself) and "offset" (theta is the logarithm of
        the offset). "width" and "height" are not implemented and raise NotImplementedError.
        `theta` holds one value per row of Y; a single value is used for every row."""
        poi = self.poi if poi is None else poi
        Y = np.atleast_2d(Y)
        theta = np.asarray(theta, dtype=float)
        if theta.size == 1:
            theta = np.full(len(Y), theta.item())
        elif theta.shape not in ((len(Y),), (len(Y), 1)):
            raise ValueError(f"theta has shape {theta.shape} for {len(Y)} rows of Y")
        theta = theta.reshape(-1)
        out = np.empty(len(Y))
        c2 = -0.5 / self.s**2
        if poi == "center":
            h = self.h[None, :]
            lw_all = self.lww[:, None] + self.lwh[None, :]
            for i, (y, c) in enumerate(zip(Y, theta)):
                L = self.w2[:, None] / (self.w2[:, None] + (c - self.design) ** 2)   # (nw, n)
                Lbar = L.mean(axis=1)
                Lt = L - Lbar[:, None]
                ybar = y.mean()
                yt = y - ybar
                E = (c2 * (yt @ yt + 2.0 * (Lt @ yt)[:, None] * h + np.sum(Lt**2, axis=1)[:, None] * h**2)
                     + self.log_F(ybar + Lbar[:, None] * h) + lw_all)
                out[i] = self.logK + logsumexp(E)
            return out
        if poi == "offset":
            h = self.h[None, :]
            lw_all = self.lw_cw[:, None] + self.lwh[None, :]
            h2L2 = self.L2[:, None] * h**2
            for i, (y, lo) in enumerate(zip(Y, theta)):
                v = y - np.exp(lo)
                E = c2 * (v @ v + 2.0 * (self.L @ v)[:, None] * h + h2L2) + lw_all
                out[i] = self.logK0 + logsumexp(E)
            return out
        raise NotImplementedError(f"conditional likelihood for {poi!r} is not implemented")


_CACHE: dict = {}


def get_quadrature(design, noise_sd: float = 0.1, poi: str = "center", **grid) -> MossbauerQuadrature:
    """Per-process cache, so that worker processes build the tables once."""
    key = (tuple(np.atleast_1d(design).tolist()), noise_sd, poi, tuple(sorted(grid.items())))
    if key not in _CACHE:
        _CACHE[key] = MossbauerQuadrature(design, noise_sd, poi, **grid)
    return _CACHE[key]


def reference_task(rng, design, n_outer: int, noise_sd: float = 0.1, poi: str = "center", grid=None):
    """Exact-inner terms for n_outer draws from the model, pooled as sums so that batches add up.

    Returns [sum v, sum v^2, n, sum j, sum j^2] with
    v = log p(y | theta) - log p(y)   (focused EIG of `poi` is E[v]) and
    j = log p(y | theta, eta) - log p(y)   (joint EIG is E[j]).
    """
    quad = get_quadrature(design, noise_sd, poi, **(grid or {}))
    model = Mossbauer(design, poi, noise_sd)
    X = model.sample_prior(rng, n_outer)
    G = model.forward(X)
    Y = G + model.sample_noise(rng, n_outer)
    lm = quad.log_marginal(Y)
    v = quad.log_conditional(Y, X[:, 0]) - lm
    j = model.log_lik(Y, G) - lm
    return np.array([v.sum(), np.sum(v * v), float(n_outer), j.sum(), np.sum(j * j)])
