"""Bartlett test from sample sizes and unbiased variances."""

import numpy as np
from scipy.stats import chi2


def bartlett15(n, s2):
    n, s2 = (np.asarray(a, dtype=float).ravel() for a in (n, s2))
    g = len(n)
    if g < 2 or len(s2) != g or not np.isfinite([n, s2]).all():
        raise ValueError("Supply finite summaries for two or more groups.")
    if np.any((n < 2) | (n != np.floor(n)) | (s2 <= 0)):
        raise ValueError("Check resolution and replication.")
    df = n - 1
    pooled = (df @ s2) / df.sum()
    log_ratio = df @ np.log(pooled / s2)
    correction = 1 + (np.sum(1 / df) - 1 / df.sum()) / (3 * (g-1))
    statistic = max(0, log_ratio / correction)
    return statistic, chi2.sf(statistic, g-1), correction


def main():
    print("Bartlett statistic, p, correction", bartlett15([5, 5], [2.5, 10]))


if __name__ == "__main__":
    main()
