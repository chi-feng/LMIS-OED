"""Layer 1 when the densities leave the range of a double: in high dimension, and with parameters
measured in very small or very large units. The estimates must be those of the literal
transcription (which works in the log domain throughout), and must not depend on the units."""
from dataclasses import replace

import numpy as np
import pytest

from lmis import PRINTED, LinearGaussian, Mossbauer, lmis
from lmis.models import GaussianPriorModel

from naive_lmis import naive_lmis

np.seterr(all="ignore")


@pytest.mark.parametrize("dim,kw,N,M", [
    (180, dict(prune="all"), 2, 2),                  # the density of q_marg at its mean is above e^709
    (180, dict(prune="all"), 12, 3),
    (300, dict(prune="all", defensive=0.1), 6, 3),
    (300, dict(prune="all", mixed_likelihood=True, max_components=4), 8, 3),
    (560, dict(prune="all"), 4, 2),                  # the prior density is below e^-745
    (560, {}, 2, 2),
], ids=lambda v: str(v).replace(" ", ""))
def test_high_dimension_matches_literal_transcription(dim, kw, N, M):
    model = LinearGaussian(dim, 0.8)
    ref, ml, cl, mus = naive_lmis(model, N, M, M, np.random.default_rng(1), **kw)
    for cutoff in (37.0, None):
        r = lmis(model, N, M, M, np.random.default_rng(1), replace(PRINTED, weight_cutoff=cutoff, **kw),
                 diagnostics=True)
        assert np.allclose(r.diag["mu"], mus, rtol=1e-8, atol=1e-8)
        assert np.allclose(r.log_ml, ml, rtol=1e-8, atol=1e-8)
        assert np.allclose(r.log_cl, cl, rtol=1e-8, atol=1e-8)
        assert r.eig == pytest.approx(ref, abs=1e-8)


class _OtherUnits(GaussianPriorModel):
    """A model with its parameters in other units, x' = scale * x. Every density changes by the
    factor scale^-dim; no estimate does."""

    def __init__(self, base, scale):
        super().__init__(scale * base.prior_mean, scale * base.prior_sd, base.noise_sd, base.n_theta,
                         base.n_obs)
        self.base, self.scale = base, scale

    def forward(self, x):
        return self.base.forward(x / self.scale)


@pytest.mark.parametrize("kw", [{}, dict(prune="all"), dict(mixed_likelihood=True, prune="ancestor"),
                                dict(defensive=0.1), dict(max_components=3), dict(cond="t")],
                         ids=lambda kw: ",".join(f"{k}={v}" for k, v in kw.items()) or "printed")
@pytest.mark.parametrize("model", [LinearGaussian(4, 0.8), Mossbauer((-1.3, 0, 1.3), "center")],
                         ids=["linear4d", "mossbauer"])
@pytest.mark.parametrize("scale", [2.0**270, 2.0**-270], ids=["large units", "small units"])
def test_estimates_do_not_depend_on_the_units(scale, model, kw):
    # Scaling all four parameters by 2^270 or 2^-270 multiplies their joint densities by
    # 2^-1080 or 2^1080, respectively. This pushes densities outside the linear range
    # and exercises the log-domain fallback when layer 1 reuses proposals.
    N, M = 70, 12
    opts = replace(PRINTED, **kw)
    scaled_opts = replace(opts, nugget=opts.nugget * scale**2, nugget_cond=opts.nugget_cond * scale**2)
    a = lmis(model, N, M, M, np.random.default_rng(42), opts, diagnostics=True)
    b = lmis(_OtherUnits(model, scale), N, M, M, np.random.default_rng(42), scaled_opts, diagnostics=True)
    assert np.array_equal(a.diag["Y"], b.diag["Y"])                      # the same outer samples
    assert np.array_equal(a.diag["ncomp"], b.diag["ncomp"]) and a.diag["ncomp"].max() > 0
    assert np.allclose(b.diag["mu"] / scale, a.diag["mu"], rtol=1e-9, atol=1e-9)
    assert np.allclose(b.diag["ess"], a.diag["ess"], rtol=1e-9)
    assert np.allclose(b.log_ml, a.log_ml, rtol=1e-9, atol=1e-9)
    assert np.allclose(b.log_cl, a.log_cl, rtol=1e-9, atol=1e-9)
    assert b.eig == pytest.approx(a.eig, abs=1e-9)
