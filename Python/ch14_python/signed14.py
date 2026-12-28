"""Exact signed ranks, sign test and a paired shift in inverse centimeters."""

from itertools import product

import numpy as np
from scipy import stats


def main():
    d = np.array([0, -1, 2, 2, 3, 4, 5, 6, 7])  # units of 0.1 inverse cm
    x = d[d != 0]
    n = len(x)
    r = stats.rankdata(abs(x))
    w = r[x > 0].sum()
    mu = r.sum() / 2
    variance = r @ r / 4
    bits = np.array(list(product([0, 1], repeat=n)))
    null = bits @ r
    p = np.mean(abs(null - mu) >= abs(w - mu))
    p_sign = np.mean(abs(bits.sum(axis=1) - n/2) >= abs((x > 0).sum() - n/2))
    print("W+, mean, variance, exact signed-rank and sign p", w, mu, variance, p, p_sign)
    assert abs(null.var() - variance) < 1e-12

    # Include the original zero and diagonal in the Walsh averages.
    averages = (d[:, None] + d) / 2
    shift = 0.1 * np.median(averages[np.triu_indices(len(d))])
    z = (w - mu) / np.sqrt(variance)
    normal = 2 * stats.norm.sf(abs(z))
    print("Shift, z, normal p", shift, z, normal)
    exact = stats.wilcoxon(x, method=stats.PermutationMethod(n_resamples=np.inf))
    approx = stats.wilcoxon(x, method="asymptotic", correction=False)
    np.testing.assert_allclose([exact.pvalue, approx.pvalue], [p, normal])


if __name__ == "__main__":
    main()
