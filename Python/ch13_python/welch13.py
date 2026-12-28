"""Welch one-way ANOVA from group sizes, means and unbiased variances."""

import numpy as np
from scipy.stats import f


def welch13(n, y, s2):
    n, y, s2 = (np.asarray(a, dtype=float).ravel() for a in (n, y, s2))
    g = len(n)
    if g < 2 or len(y) != g or len(s2) != g:
        raise ValueError("Supply one size, mean and variance for each of at least two groups.")
    if not np.isfinite([n, y, s2]).all() or np.any((n < 2) | (n != np.floor(n)) | (s2 <= 0)):
        raise ValueError("Use finite summaries, integer sizes of at least two and positive variances.")
    w = n / s2
    h = w / w.sum()
    center = h @ y
    q = np.sum(w * (y - center)**2)
    a = np.sum((1 - h)**2 / (n - 1))
    correction = 1 + 2 * (g-2) * a / (g**2 - 1)
    statistic = q / ((g-1) * correction)
    df = (g-1, (g**2 - 1) / (3*a))
    return statistic, df, f.sf(statistic, *df)


def main():
    print("F, degrees of freedom, p")
    print(welch13([4, 5, 6], [1, 2, 3], [1, 2, 4]))


if __name__ == "__main__":
    main()
