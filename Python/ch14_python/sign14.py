"""Sign test and an order-statistic confidence interval for the median."""

import numpy as np
from scipy import stats


def main():
    d = np.array([-3, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11])
    x = d[d != 0]
    n = len(x)
    assert n > 0
    s = np.count_nonzero(x > 0)
    k = np.arange(n + 1)
    mass = stats.binom.pmf(k, n, 0.5)
    right = mass[k >= s].sum()
    two = mass[abs(2*k - n) >= abs(2*s - n)].sum()
    print("Nonzero, positive, one-sided and two-sided p", n, s, right, two)
    assert abs(two - stats.binomtest(s, n).pvalue) < 1e-12

    z = np.array([-3.1, -1.2, 0.8, 2.1, 3.4, 4.6, 5.1, 6.5, 7.3, 8.4, 9.1, 11.5])
    assert len(z) == n and np.all(np.diff(z) >= 0)
    ranks = np.arange(1, n//2 + 1)
    coverage = 1 - 2 * np.cumsum(mass[:n//2])
    print("Lower rank and coverage")
    print(np.column_stack((ranks, coverage)))
    j = np.flatnonzero(coverage >= 0.95)[-1]
    print("Median, limits, coverage", np.median(z), z[j], z[-1-j], coverage[j])


if __name__ == "__main__":
    main()
