"""The paired comparison of lmis.tasks: its exact-inner reference and its common outer samples."""
from dataclasses import replace

import numpy as np
import pytest

from lmis import PRINTED, LinearGaussian, Mossbauer, lmis
from lmis.mossbauer_quad import get_quadrature
from lmis.tasks import lmis_variants_task

np.seterr(all="ignore")
GRID = dict(step_c=0.1, step_w=0.1, step_h=0.06)      # coarse quadrature grid, enough for these checks


@pytest.mark.parametrize("focused", [True, False])
def test_variants_reference_matches_the_requested_eig_mossbauer(focused):
    # U_tilde uses p(y | theta) for the focused EIG and the likelihood p(y | theta, eta) itself
    # for the joint EIG; the marginal likelihood comes from the quadrature in both cases
    m = Mossbauer((-1.3, 0.0, 1.3), "center")
    N, M = 100, 100
    out = lmis_variants_task(np.random.default_rng(3), m, N=N, M=M, variants=(PRINTED,), focused=focused,
                             quad=GRID)
    r = lmis(m, N, M, M, np.random.default_rng(3), PRINTED, focused=focused, diagnostics=True)
    X, Y = r.diag["X"], r.diag["Y"]
    q = get_quadrature(m.design, m.noise_sd, m.poi, **GRID)
    lc = q.log_conditional(Y, X[:, 0]) if focused else m.log_lik(Y, m.forward(X))
    assert out[0] == pytest.approx(np.mean(lc - q.log_marginal(Y)), abs=1e-12)
    assert out[1] == r.eig
    # on common outer samples the estimate differs from its reference by the inner error only
    # (0.04 focused, 0.16 joint here); the focused and the joint EIG are about 3 apart
    assert abs(out[1] - out[0]) < 0.5


def test_variants_must_agree_in_sort():
    # Sorting decides which noise draw accompanies which parameter sample, so option sets that
    # differ in `sort` do not see the same (theta_i, eta_i, y_i) for the same seed.
    lg = LinearGaussian(4, 0.8)
    nosort = replace(PRINTED, sort=False)
    a = lmis(lg, 6, 4, 4, np.random.default_rng(1), PRINTED, diagnostics=True).diag
    b = lmis(lg, 6, 4, 4, np.random.default_rng(1), nosort, diagnostics=True).diag
    rows = [int(np.flatnonzero((a["X"] == x).all(axis=1))[0]) for x in b["X"]]
    assert np.array_equal(a["X"][rows], b["X"]) and not np.allclose(a["Y"][rows], b["Y"])
    for variants in ((PRINTED, nosort), (nosort, PRINTED, PRINTED)):
        with pytest.raises(ValueError, match="sort"):
            lmis_variants_task(np.random.default_rng(1), lg, N=6, M=4, variants=variants)
    # unsorted variants among themselves are paired, with the reference on their own samples
    out = lmis_variants_task(np.random.default_rng(1), lg, N=6, M=4,
                             variants=(nosort, replace(nosort, prune="none")))
    assert out[0] == pytest.approx(np.mean(lg.log_conditional(b["Y"], b["X"][:, :1]) - lg.log_marginal(b["Y"])),
                                   abs=1e-12)
    assert out[1] == lmis(lg, 6, 4, 4, np.random.default_rng(1), nosort).eig
    assert out[3] == lmis(lg, 6, 4, 4, np.random.default_rng(1), replace(nosort, prune="none")).eig


def test_variants_task_takes_only_the_seed_of_its_generator():
    # the generator is not advanced: called twice with the same one, the task repeats itself
    lg = LinearGaussian(4, 0.8)
    rng = np.random.default_rng(1)
    first = lmis_variants_task(rng, lg, N=40, M=6, variants=(PRINTED,))
    assert np.array_equal(lmis_variants_task(rng, lg, N=40, M=6, variants=(PRINTED,)), first)
    assert rng.random() == np.random.default_rng(1).random()
    other = lmis_variants_task(np.random.default_rng(2), lg, N=40, M=6, variants=(PRINTED,))
    assert not np.array_equal(other, first)
