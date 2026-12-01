"""Random-effects pooling variants for sensitivity checks (post-hoc; never primary).
Primary method stays src.pool.dl_pool (DL tau2 + Hartung-Knapp, 90%)."""
import numpy as np
from scipy import stats, optimize


def tau2_dl(x, v):
    w = 1 / v
    mu_fe = np.sum(w * x) / np.sum(w)
    Q = np.sum(w * (x - mu_fe) ** 2)
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    return max(0.0, (Q - (len(x) - 1)) / C)


def _neg_reml(tau2, x, v):
    w = 1 / (v + tau2)
    mu = np.sum(w * x) / np.sum(w)
    return 0.5 * (np.sum(np.log(v + tau2)) + np.log(np.sum(w)) + np.sum(w * (x - mu) ** 2))


def tau2_reml(x, v):
    hi = max(10 * np.var(x, ddof=1), 10 * v.max(), 1.0)
    r = optimize.minimize_scalar(_neg_reml, bounds=(0, hi), args=(x, v), method="bounded",
                                 options={"xatol": 1e-12})
    return r.x if _neg_reml(r.x, x, v) < _neg_reml(0.0, x, v) else 0.0


def pool(x, se, tau2_method="dl", ci="hk", level=0.90):
    """Returns dict: mu, low, high, tau2, se_mu (Wald SE), pi_low, pi_high.
    ci: 'hk' (Hartung-Knapp), 'mhk' (modified HK, q floored at 1), 'wald' (normal)."""
    x, se = np.asarray(x, float), np.asarray(se, float)
    k = len(x)
    if k < 2:
        return None
    v = se ** 2
    tau2 = tau2_dl(x, v) if tau2_method == "dl" else tau2_reml(x, v)
    w = 1 / (v + tau2)
    mu = np.sum(w * x) / np.sum(w)
    se_wald = np.sqrt(1 / np.sum(w))
    a = 1 - (1 - level) / 2
    if ci == "wald":
        half = stats.norm.ppf(a) * se_wald
    else:
        q = np.sum(w * (x - mu) ** 2) / (k - 1)
        if ci == "mhk":
            q = max(q, 1.0)
        half = stats.t.ppf(a, k - 1) * np.sqrt(q) * se_wald
    out = {"mu": mu, "low": mu - half, "high": mu + half, "tau2": tau2, "se_mu": se_wald}
    out.update(prediction_interval(mu, se_wald, tau2, k, level))
    return out


def prediction_interval(mu, se_mu, tau2, k, level=0.90):
    """IntHout et al. 2016 / Higgins 2009: mu +/- t(k-2) sqrt(tau2 + se_mu^2). Needs k >= 3."""
    if k < 3:
        return {"pi_low": np.nan, "pi_high": np.nan}
    half = stats.t.ppf(1 - (1 - level) / 2, k - 2) * np.sqrt(tau2 + se_mu ** 2)
    return {"pi_low": mu - half, "pi_high": mu + half}


def bayes_halfnormal(x, se, scale, level=0.90, n_tau=4000, n_mu=8000):
    """Normal-normal model, flat prior on mu, half-normal(scale) prior on tau.
    Marginal posterior of mu by grid integration over tau (exact given the grid).
    Returns equal-tailed credible interval and posterior median of mu."""
    x, se = np.asarray(x, float), np.asarray(se, float)
    v = se ** 2
    tau = np.linspace(0, 8 * scale + 3 * np.std(x), n_tau)
    logp = np.empty(n_tau)
    mhat = np.empty(n_tau)
    shat = np.empty(n_tau)
    for i, t in enumerate(tau):
        w = 1 / (v + t ** 2)
        m = np.sum(w * x) / np.sum(w)
        mhat[i], shat[i] = m, np.sqrt(1 / np.sum(w))
        logp[i] = (-0.5 * t ** 2 / scale ** 2                      # half-normal prior
                   - 0.5 * np.sum(np.log(v + t ** 2))
                   - 0.5 * np.log(np.sum(w))
                   - 0.5 * np.sum(w * (x - m) ** 2))
    p = np.exp(logp - logp.max())
    p /= p.sum()
    lo = (mhat - 8 * shat).min()
    hi = (mhat + 8 * shat).max()
    grid = np.linspace(lo, hi, n_mu)
    cdf = (p[:, None] * stats.norm.cdf(grid[None, :], mhat[:, None], shat[:, None])).sum(0)
    a = (1 - level) / 2
    return {"mu": np.interp(0.5, cdf, grid), "low": np.interp(a, cdf, grid),
            "high": np.interp(1 - a, cdf, grid), "tau_post_median": np.interp(0.5, np.cumsum(p), tau)}
