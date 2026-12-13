"""Linear-Gaussian closed forms: tight tolerances (these are deterministic identities)."""
import numpy as np
import pytest

from lmis import LinearGaussian, exact_inner, posterior_is
from lmis.figdata import FIGURE_DATA, published

# the published plot data are not in the repository: these tests run only where they are found
needs_figure_data = pytest.mark.skipif(not FIGURE_DATA.is_dir(), reason=f"no published figure data at {FIGURE_DATA}")


def test_2d_example_matches_printed_formulas():
    # Section 2 example: G = diag(d, 1 - d), sigma = 0.1 (eqs. 2.5 and 2.6)
    s = 0.1
    for d in np.linspace(0.0, 1.0, 21):
        m = LinearGaussian(noise_sd=s, G=np.diag([d, 1.0 - d]))
        joint = 0.5 * np.log(((1 - d) ** 2 + s**2) * (d**2 + s**2) / s**4)
        marg = 0.5 * np.log(1 + d**2 / s**2)
        assert m.eig_joint() == pytest.approx(joint, abs=1e-12)
        assert m.eig_focused() == pytest.approx(marg, abs=1e-12)


@needs_figure_data
def test_2d_example_matches_published_curve():
    pub = published("linear-gaussian-2d-eig/data/gauss2d.csv")
    names = list(pub)
    d = pub[names[0]]
    mine = np.array([[LinearGaussian(noise_sd=0.1, G=np.diag([x, 1 - x])).eig_joint(),
                      LinearGaussian(noise_sd=0.1, G=np.diag([x, 1 - x])).eig_focused()] for x in d])
    cols = np.column_stack([pub[n] for n in names[1:]])
    # each published column must coincide with one of the two closed forms
    for j in range(cols.shape[1]):
        err = np.abs(mine - cols[:, [j]]).max(axis=0).min()
        assert err < 1e-9


@pytest.mark.parametrize("n", [4, 8])
def test_closed_form_against_direct_gaussian_formulas(n):
    # U_joint = -1/2 log det Gamma_post, U_marg = -1/2 log (Gamma_post)_11, with the textbook
    # form Gamma_post = Gamma_pr - Gamma_pr G' (G Gamma_pr G' + Gamma_obs)^-1 G Gamma_pr
    for d in (0.0, 0.3, 0.8, 0.93, 1.0):
        m = LinearGaussian(n, d)
        G, s2 = m.G, m.noise_sd**2
        post = np.eye(n) - G.T @ np.linalg.solve(G @ G.T + s2 * np.eye(n), G)
        assert np.allclose(post, m.posterior_cov(), rtol=0, atol=1e-13)
        assert m.eig_joint() == pytest.approx(-0.5 * np.log(np.linalg.det(post)), abs=1e-11)
        assert m.eig_focused() == pytest.approx(-0.5 * np.log(post[0, 0]), abs=1e-12)


@needs_figure_data
def test_4d_closed_form_matches_published_exact_columns():
    # The matrix with every off-diagonal entry equal to one is the one that was used
    sw = published("linear-gaussian-4d-design-sweep/data/sweep4d.csv")
    swj = published("linear-gaussian-4d-design-sweep/data/sweep4d_joint.csv")
    marg = np.array([LinearGaussian(4, d).eig_focused() for d in sw["designs"]])
    joint = np.array([LinearGaussian(4, d).eig_joint() for d in swj["designs"]])
    assert np.abs(marg - sw["exact"]).max() < 1e-12
    assert np.abs(joint - swj["exact"]).max() < 1e-12


@needs_figure_data
def test_matrix_as_first_printed_does_not_match():
    # the matrix as first displayed in the paper (ones only in the two corners) gives other values
    sw = published("linear-gaussian-4d-design-sweep/data/sweep4d.csv")
    d = 0.5
    G = np.diag([5 * d] + [5 * (1 - d)] * 3).astype(float)
    G[0, -1] = G[-1, 0] = 1.0
    wrong = LinearGaussian(noise_sd=0.4, G=G).eig_focused()
    right = sw["exact"][np.argmin(np.abs(sw["designs"] - d))]
    assert abs(wrong - right) > 0.05


def test_optimal_designs():
    d = np.linspace(0, 1, 1001)
    m4 = np.array([LinearGaussian(4, x).eig_focused() for x in d])
    j4 = np.array([LinearGaussian(4, x).eig_joint() for x in d])
    m8 = np.array([LinearGaussian(8, x).eig_focused() for x in d])
    assert d[m4.argmax()] == pytest.approx(0.94, abs=0.011)   # paper: "approximately 0.93"
    assert d[j4.argmax()] == 0.0
    assert d[m8.argmax()] == 1.0                              # the 0.93 statement is n = 4 only


@pytest.mark.parametrize("n", [4, 8])
def test_exact_log_marginal_and_conditional_integrate_correctly(n):
    # check the closed-form inner quantities by brute-force Monte Carlo at one outer sample
    rng = np.random.default_rng(5)
    m = LinearGaussian(n, 0.2, noise_sd=1.5)        # wide likelihood, so that prior MC converges
    x = m.sample_prior(rng, 1)
    y = m.forward(x) + m.sample_noise(rng, 1)
    xs = m.sample_prior(rng, 400_000)
    lik = np.exp(m.log_lik(y[0], m.forward(xs)))
    assert np.log(lik.mean()) == pytest.approx(m.log_marginal(y)[0], abs=5 * lik.std() / lik.mean() / np.sqrt(lik.size))
    xc = xs.copy()
    xc[:, 0] = x[0, 0]
    lik = np.exp(m.log_lik(y[0], m.forward(xc)))
    assert np.log(lik.mean()) == pytest.approx(m.log_conditional(y, x[:, :1])[0],
                                                abs=5 * lik.std() / lik.mean() / np.sqrt(lik.size))


@pytest.mark.parametrize("n", [4, 8])
def test_exact_inner_estimator_is_unbiased(n):
    m = LinearGaussian(n, 0.8)
    rng = np.random.default_rng(11)
    r = exact_inner(m, 400_000, rng)
    v = r.log_cl - r.log_ml
    assert r.eig == pytest.approx(m.eig_focused(), abs=4 * v.std() / np.sqrt(v.size))
    rj = exact_inner(m, 400_000, rng, focused=False)
    vj = rj.log_cl - rj.log_ml
    assert rj.eig == pytest.approx(m.eig_joint(), abs=4 * vj.std() / np.sqrt(vj.size))


@pytest.mark.parametrize("n", [4, 8])
def test_exact_posterior_biasing_is_zero_variance(n):
    # importance sampling from the normalised posterior returns the exact normalising constants
    m = LinearGaussian(n, 0.8)
    r = posterior_is(m, 40, 3, 3, np.random.default_rng(3))
    rng = np.random.default_rng(3)
    X = m.sample_prior(rng, 40)
    Y = m.forward(X) + m.sample_noise(rng, 40)
    assert np.abs(r.log_ml - m.log_marginal(Y)).max() < 1e-9
    assert np.abs(r.log_cl - m.log_conditional(Y, X[:, :1])).max() < 1e-9
