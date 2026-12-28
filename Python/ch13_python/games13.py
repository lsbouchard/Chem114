"""Games–Howell pairwise comparisons with unequal variances."""

from itertools import combinations

import numpy as np
from scipy.stats import studentized_range

from qtail13 import qtail13
from welch13 import welch13


def games13(n, y, s2):
    """Use one-based group labels in the returned table."""
    welch13(n, y, s2)  # Validate the same summaries.
    n, y, s2 = (np.asarray(a, dtype=float).ravel() for a in (n, y, s2))
    v = s2 / n
    g = len(n)
    rows = []
    for i, j in combinations(range(g), 2):
        d = y[j] - y[i]
        se = np.sqrt(v[i] + v[j])
        nu = se**4 / (v[i]**2 / (n[i]-1) + v[j]**2 / (n[j]-1))
        p = qtail13(np.sqrt(2) * abs(d) / se, g, nu)
        half = studentized_range.ppf(0.95, g, nu) * se / np.sqrt(2)
        rows.append([j+1, i+1, d, se, nu, d-half, d+half, p])
    return np.array(rows)


def main():
    print("Group j, i, difference j-i, SE, df, lower, upper, adjusted p")
    print(games13([4, 5, 6], [1, 2, 3], [1, 2, 4]))


if __name__ == "__main__":
    main()
