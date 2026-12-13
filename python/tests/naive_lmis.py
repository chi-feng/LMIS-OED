"""Reference implementation of Algorithms 1 and 2 with the same default nugget and cap as lmis.

The tests use scipy.stats densities and sum the mixture terms for every sample. With sorting
enabled, lmis.estimators.lmis draws random numbers in the same order for comparison.
"""
import numpy as np
from scipy.special import logsumexp
from scipy.stats import multivariate_normal, multivariate_t


def naive_lmis(model, N, M1, M2, rng, nu=2.5, nugget=1e-3, nugget_cond=0.0, defensive=0.0,
               prune="paper", max_components=100, mixed_likelihood=False, cond="gaussian",
               focused=True):
    p = model.dim
    nt = model.n_theta if focused else p
    ne = p - nt
    nug_c = nugget_cond
    delta = defensive
    prior = multivariate_normal(model.prior_mean, np.diag(model.prior_sd**2))

    X = model.sample_prior(rng, N)
    lp = prior.logpdf(X)
    order = np.argsort(-lp, kind="stable")
    X, lp = X[order], lp[order]
    G = model.forward(X)
    Y = G + model.sample_noise(rng, N)

    q = []          # frozen t distributions (the t part of q_marg^(m))
    XM, GM = [], []
    log_ml, log_cl, mus = np.empty(N), np.empty(N), np.empty((N, p))

    def log_qmarg(m, x):
        lt = q[m].logpdf(x)
        if delta == 0.0:
            return lt
        return np.logaddexp(np.log1p(-delta) + lt, np.log(delta) + prior.logpdf(x))

    for i in range(N):
        # index set J^(i)
        J = []
        if i > 0 and prune != "none":
            lq_i = np.array([q[m].logpdf(X[i]) for m in range(i)])
            cand = np.argsort(-lq_i, kind="stable")
            if max_components is not None:
                cand = cand[:max_components - 1]
            for m in cand:
                if prune == "all":
                    J.append(m)
                elif prune == "paper" and lq_i[m] > lp[i]:
                    J.append(m)
                elif prune == "ancestor" and lq_i[m] > lp[m]:
                    J.append(m)
            J = sorted(J)
        # Algorithm 2
        S = np.concatenate([X] + [XM[m] for m in J])
        Gs = np.concatenate([G] + [GM[m] for m in J])
        L = len(S)
        ll = model.log_lik(Y[i], Gs)
        if mixed_likelihood:
            ll = ll.copy()
            ll[:N] -= logsumexp(ll[:N])
        lps = prior.logpdf(S)
        terms = [np.log(N / L) + lps] + [np.log(M1 / L) + log_qmarg(m, S) for m in J]
        lqpost = logsumexp(np.stack(terms), axis=0)
        lw = ll + lps - lqpost
        w = np.exp(lw - logsumexp(lw))
        mu = w @ S
        Sig = (S - mu).T @ ((S - mu) * w[:, None]) + nugget * np.eye(p)
        mus[i] = mu
        # Algorithm 1: marginal likelihood
        qi = multivariate_t(mu, Sig, df=nu)
        q.append(qi)
        Lc = np.linalg.cholesky(0.5 * (Sig + Sig.T))
        sc = np.sqrt(nu / rng.chisquare(nu, M1))
        xs = mu + sc[:, None] * (rng.standard_normal((M1, p)) @ Lc.T)
        if delta > 0.0:
            mask = rng.random(M1) < delta
            xs[mask] = model.sample_prior(rng, int(mask.sum()))
        gs = model.forward(xs)
        XM.append(xs)
        GM.append(gs)
        log_ml[i] = logsumexp(model.log_lik(Y[i], gs) + prior.logpdf(xs) - log_qmarg(i, xs)) - np.log(M1)
        # Algorithm 1: conditional likelihood
        if ne == 0:
            log_cl[i] = model.log_lik(Y[i], G[i])
            continue
        th = X[i, :nt]
        Stt, Ste, See = Sig[:nt, :nt], Sig[:nt, nt:], Sig[nt:, nt:]
        if cond == "marginal":
            cm, scale, nu_c = mu[nt:], See, nu
        else:
            cm = mu[nt:] + Ste.T @ np.linalg.solve(Stt, th - mu[:nt])
            scale = See - Ste.T @ np.linalg.solve(Stt, Ste)
            nu_c = nu
            if cond == "t":
                dq = (th - mu[:nt]) @ np.linalg.solve(Stt, th - mu[:nt])
                scale = scale * (nu + dq) / (nu + nt)
                nu_c = nu + nt
        scale = scale + nug_c * np.eye(ne)
        qc = multivariate_t(cm, scale, df=nu_c)
        Lcc = np.linalg.cholesky(0.5 * (scale + scale.T))
        sc = np.sqrt(nu_c / rng.chisquare(nu_c, M2))
        eta = cm + sc[:, None] * (rng.standard_normal((M2, ne)) @ Lcc.T)
        if delta > 0.0:
            mask = rng.random(M2) < delta
            eta[mask] = model.sample_prior_eta(rng, int(mask.sum()), th)
        lpe = model.log_prior_eta(eta, th)
        lqc = np.atleast_1d(qc.logpdf(eta))
        if delta > 0.0:
            lqc = np.logaddexp(np.log1p(-delta) + lqc, np.log(delta) + lpe)
        xc = np.concatenate([np.tile(th, (M2, 1)), eta], axis=1)
        log_cl[i] = logsumexp(model.log_lik(Y[i], model.forward(xc)) + lpe - lqc) - np.log(M2)
    return float(np.mean(log_cl - log_ml)), log_ml, log_cl, mus
