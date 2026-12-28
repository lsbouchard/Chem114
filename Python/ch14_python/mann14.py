"""Mann–Whitney test with half credit for equal lifetimes."""

from itertools import combinations

import numpy as np
from scipy import stats


def main():
    x, y = np.array([4, 5, 6, 7]), np.array([1, 2, 3, 4])  # ns
    m, n = len(x), len(y)
    total = m + n
    u = np.sum((x[:, None] > y) + 0.5 * (x[:, None] == y))
    ranks = stats.rankdata(np.r_[x, y])
    sets = np.array(list(combinations(range(total), m)))
    null = ranks[sets].sum(axis=1) - m * (m+1) / 2
    mu = m*n / 2
    right = np.mean(null >= u)
    two = np.mean(abs(null - mu) >= abs(u - mu))
    print("U, superiority, one-sided and two-sided exact p", u, u/(m*n), right, two)
    assert u == ranks[:m].sum() - m*(m+1)/2

    v = m*n / (total * (total-1)) * np.sum((ranks - ranks.mean())**2)
    z = max(0, abs(u - mu) - 0.5) / np.sqrt(v)
    p_normal = 2 * stats.norm.sf(z)
    print("Variance, continuity-corrected z, approximate p", v, z, p_normal)
    assert abs(v - null.var()) < 1e-12
    # With ties use label permutations for the exact reference distribution.
    exact = stats.mannwhitneyu(x, y, method=stats.PermutationMethod(n_resamples=np.inf))
    approx = stats.mannwhitneyu(x, y, method="asymptotic")
    np.testing.assert_allclose([exact.pvalue, approx.pvalue], [two, p_normal])


if __name__ == "__main__":
    main()
