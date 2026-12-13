"""The two experimental-design models of the paper.

Both have the same shape: parameters x = (theta, eta) with independent Gaussian priors in the
working parametrisation, a forward model G(x, d) and additive Gaussian noise,
    y = G(theta, eta, d) + eps,   eps ~ N(0, noise_sd^2 I).
The parameter(s) of interest come first in x. A model object is bound to one design d.

Because the priors are independent, the conditional prior p(eta | theta) is the marginal prior of
eta. `log_prior_eta` returns the normalised log density used in the conditional-likelihood
weight in eq. (3.6).
"""
from __future__ import annotations

import numpy as np

from .linalg import LOG2PI


class GaussianPriorModel:
    name = "model"

    def __init__(self, prior_mean, prior_sd, noise_sd: float, n_theta: int, n_obs: int):
        self.prior_mean = np.asarray(prior_mean, dtype=float)
        self.prior_sd = np.asarray(prior_sd, dtype=float)
        self.noise_sd = float(noise_sd)
        self.dim = self.prior_mean.size
        self.n_theta = int(n_theta)
        self.n_eta = self.dim - self.n_theta
        self.n_obs = int(n_obs)
        if (self.prior_sd.shape != self.prior_mean.shape or not 1 <= self.n_theta <= self.dim
                or self.n_obs < 1):
            raise ValueError("inconsistent sizes: need 1 <= n_theta <= dim and n_obs >= 1")
        if not (np.all(np.isfinite(self.prior_mean)) and np.all(np.isfinite(self.prior_sd))
                and np.all(self.prior_sd > 0.0) and 0.0 < self.noise_sd < np.inf):
            raise ValueError("prior means must be finite, prior and noise standard deviations "
                             "positive and finite")
        self._lp_const = -0.5 * self.dim * LOG2PI - np.sum(np.log(self.prior_sd))
        self._lpe_const = -0.5 * self.n_eta * LOG2PI - np.sum(np.log(self.prior_sd[self.n_theta:]))
        self._ll_const = -self.n_obs * (0.5 * LOG2PI + np.log(self.noise_sd))

    # ---- prior -------------------------------------------------------------------------------
    def sample_prior(self, rng: np.random.Generator, n: int) -> np.ndarray:
        return self.prior_mean + self.prior_sd * rng.standard_normal((n, self.dim))

    def log_prior(self, x: np.ndarray) -> np.ndarray:
        z = (x - self.prior_mean) / self.prior_sd
        return self._lp_const - 0.5 * np.sum(z * z, axis=-1)

    def sample_prior_eta(self, rng: np.random.Generator, n: int, theta=None) -> np.ndarray:
        """Draws from p(eta | theta)."""
        nt = self.n_theta
        return self.prior_mean[nt:] + self.prior_sd[nt:] * rng.standard_normal((n, self.n_eta))

    def log_prior_eta(self, eta: np.ndarray, theta=None) -> np.ndarray:
        """Normalised log p(eta | theta)."""
        nt = self.n_theta
        z = (eta - self.prior_mean[nt:]) / self.prior_sd[nt:]
        return self._lpe_const - 0.5 * np.sum(z * z, axis=-1)

    # ---- likelihood --------------------------------------------------------------------------
    def forward(self, x: np.ndarray) -> np.ndarray:  # pragma: no cover - interface
        raise NotImplementedError

    def sample_noise(self, rng: np.random.Generator, n: int) -> np.ndarray:
        return self.noise_sd * rng.standard_normal((n, self.n_obs))

    def log_lik(self, y: np.ndarray, g: np.ndarray) -> np.ndarray:
        """log p(y | x, d) given cached model output g = G(x, d); broadcasts over leading axes.

        Non-finite model output (possible for heavy-tailed proposals in the Mossbauer model,
        where exp() can overflow) is given likelihood zero.
        """
        r = (y - g) / self.noise_sd
        ll = self._ll_const - 0.5 * np.sum(r * r, axis=-1)
        return np.where(np.isfinite(ll), ll, -np.inf)


class LinearGaussian(GaussianPriorModel):
    """Linear-Gaussian model y = G(d, k) x + eps, x ~ N(0, I).

    The default G uses the diagonal of eq. (4.1), k d followed by k (1 - d). The code fills
    every off-diagonal entry with 1. The printed matrix shows ones only in the two opposite
    off-diagonal corners.
    """
    name = "linear-gaussian"

    def __init__(self, n: int = 4, d: float = 0.8, k: float = 5.0, noise_sd: float = 0.4,
                 n_theta: int = 1, G: np.ndarray | None = None):
        if G is None:
            if n < 1:
                raise ValueError("the dimension n must be at least 1")
            G = np.ones((n, n))
            G[0, 0] = k * d
            for i in range(1, n):
                G[i, i] = k * (1.0 - d)
        self.G = np.asarray(G, dtype=float)
        if not np.all(np.isfinite(self.G)):
            raise ValueError("the design matrix must be finite (d and k finite)")
        self.d, self.k = d, k
        n_obs, n = self.G.shape
        super().__init__(np.zeros(n), np.ones(n), noise_sd, n_theta, n_obs)

    def forward(self, x: np.ndarray) -> np.ndarray:
        return x @ self.G.T

    # ---- closed forms ------------------------------------------------------------------------
    def posterior_cov(self) -> np.ndarray:
        return np.linalg.inv(np.eye(self.dim) + self.G.T @ self.G / self.noise_sd**2)

    def posterior_mean(self, y: np.ndarray) -> np.ndarray:
        return y @ (self.G @ self.posterior_cov()) / self.noise_sd**2

    def eig_joint(self) -> float:
        return -0.5 * float(np.linalg.slogdet(self.posterior_cov())[1])

    def eig_focused(self) -> float:
        nt = self.n_theta
        return -0.5 * float(np.linalg.slogdet(self.posterior_cov()[:nt, :nt])[1])

    @staticmethod
    def _mvn_logpdf(r: np.ndarray, S: np.ndarray) -> np.ndarray:
        L = np.linalg.cholesky(S)
        z = np.linalg.solve(L, r.T).T
        return -0.5 * r.shape[-1] * LOG2PI - np.sum(np.log(np.diag(L))) - 0.5 * np.sum(z * z, axis=-1)

    def log_marginal(self, y: np.ndarray) -> np.ndarray:
        """Exact log p(y | d)."""
        S = self.G @ self.G.T + self.noise_sd**2 * np.eye(self.n_obs)
        return self._mvn_logpdf(np.atleast_2d(y), S)

    def log_conditional(self, y: np.ndarray, theta: np.ndarray) -> np.ndarray:
        """Exact log p(y | theta, d) (nuisance parameters integrated out)."""
        nt = self.n_theta
        Gt, Ge = self.G[:, :nt], self.G[:, nt:]
        S = Ge @ Ge.T + self.noise_sd**2 * np.eye(self.n_obs)
        return self._mvn_logpdf(np.atleast_2d(y) - np.atleast_2d(theta) @ Gt.T, S)


class Mossbauer(GaussianPriorModel):
    """Mossbauer spectroscopy example (section 4.2).

    y_j = offset - height * width^2 / (width^2 + (center - d_j)^2) + eps_j,  eps_j ~ N(0, 0.1^2),
    center ~ N(0, 1), log width ~ N(0, 0.3^2), log height ~ N(0, 0.3^2), log offset ~ N(1, 0.2^2).
    The working parameters are (center, log width, log height, log offset), reordered so that the
    parameter of interest `poi` is first.
    """
    name = "mossbauer"
    PARAMS = ("center", "width", "height", "offset")
    PRIOR_MEAN = np.array([0.0, 0.0, 0.0, 1.0])
    PRIOR_SD = np.array([1.0, 0.3, 0.3, 0.2])

    def __init__(self, design=(-1.3, 0.0, 1.3), poi: str = "center", noise_sd: float = 0.1):
        self.design = np.atleast_1d(np.asarray(design, dtype=float))
        if not np.all(np.isfinite(self.design)):
            raise ValueError("the design must be finite")
        k = self.PARAMS.index(poi)
        self.poi = poi
        self.perm = [k] + [j for j in range(4) if j != k]   # working order -> natural order
        self.inv = np.argsort(self.perm)                    # natural order -> working order
        super().__init__(self.PRIOR_MEAN[self.perm], self.PRIOR_SD[self.perm], noise_sd, 1,
                         self.design.size)

    def natural(self, x: np.ndarray) -> np.ndarray:
        """Columns reordered to (center, log width, log height, log offset)."""
        return x[..., self.inv]

    def forward(self, x: np.ndarray) -> np.ndarray:
        xn = x[..., self.inv]
        with np.errstate(over="ignore", invalid="ignore"):
            center = xn[..., 0:1]
            inv_w2 = np.exp(-2.0 * xn[..., 1:2])
            height = np.exp(xn[..., 2:3])
            offset = np.exp(xn[..., 3:4])
            dev = (center - self.design) ** 2
            return offset - height / (1.0 + dev * inv_w2)
