"""Lack of fit, combining measurements, grouped counts and exact association."""

from itertools import permutations

import numpy as np
from scipy import stats
from scipy.optimize import brentq, minimize


def report(obs, expected, df):
    q = np.sum((obs - expected)**2 / expected)
    print("Chi-square, p, expected counts", q, stats.chi2.sf(q, df), expected)


def main():
    x = np.repeat(np.arange(5), 2)
    y = np.array([0.11, 0.09, 1.12, 1.08, 2.08, 2.12, 3.05, 3.09, 3.86, 3.90])
    print("Observations, coefficients, RSS, pure error, F, p")
    for n in (8, 10):
        design = np.column_stack((np.ones(n), x[:n]))
        v = y[:n]
        b = np.linalg.lstsq(design, v, rcond=None)[0]
        rss = np.sum((v - design @ b)**2)
        groups = v.reshape(-1, 2)
        pure = np.sum((groups - groups.mean(axis=1, keepdims=True))**2)
        d1, d2 = len(groups) - 2, n - len(groups)
        f = ((rss - pure) / d1) / (pure / d2)
        print(n, b, rss, pure, f, stats.f.sf(f, d1, d2))

    mass = np.array([91.161, 91.174, 91.186, 91.188])
    sd = np.array([0.013, 0.011, 0.013, 0.013])
    w = 1 / sd**2
    m = np.average(mass, weights=w)
    q = np.sum(((mass - m) / sd)**2)
    print("Combined mass, SE, chi-square, p", m, 1/np.sqrt(w.sum()), q, stats.chi2.sf(q, 3))
    print("Calibration line p", stats.chi2.sf(4.755636, 3))

    # The last bin includes all counts of four or more.
    obs = np.array([9, 9, 10, 14, 6])
    k = np.arange(4)

    def score(a):
        tail = stats.poisson.sf(3, a)
        return obs[:4] @ k / a - obs[:4].sum() + obs[4] * stats.poisson.pmf(3, a) / tail

    a = brentq(score, 0.1, 10)
    expected = obs.sum() * np.r_[stats.poisson.pmf(k, a), stats.poisson.sf(3, a)]
    print("Poisson mean", a)
    report(obs, expected, 3)

    obs = np.array([12, 7, 13, 8, 11, 2, 13])
    edges = np.r_[-np.inf, np.arange(62.5, 68), np.inf]

    def probabilities(params):
        mu, log_sd = params
        return np.diff(stats.norm.cdf(edges, mu, np.exp(log_sd)))

    fit = minimize(lambda b: -obs @ np.log(probabilities(b)), [65, np.log(3)],
                   method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-10})
    assert fit.success
    print("Normal mean and SD", fit.x[0], np.exp(fit.x[1]))
    report(obs, obs.sum() * probabilities(fit.x), 4)

    u = np.arange(-2, 3)
    dots = np.array(list(permutations(u))) @ u
    print("Exact permutation p", np.mean(abs(dots) >= 6))


if __name__ == "__main__":
    main()
