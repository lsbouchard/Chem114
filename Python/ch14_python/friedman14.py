"""Friedman statistic and an exact within-block permutation test."""

from itertools import permutations, product

import numpy as np
from scipy import stats


def main():
    y = np.array([[21, 23, 26], [37, 36, 41], [18, 20, 22], [30, 30, 34], [25, 27, 29]])
    b, k = y.shape
    ranks = stats.rankdata(y, axis=1)
    center = (k + 1) / 2
    d = ranks.sum(axis=0) - b * center
    v = np.sum((ranks - center)**2)
    assert v > 0, "Every block is tied"
    q = (k-1) * (d @ d) / v
    w = q / (b * (k-1))
    p = stats.chi2.sf(q, k-1)
    print("Rank sums, Q, Kendall W, asymptotic p", ranks.sum(axis=0), q, w, p)
    np.testing.assert_allclose(stats.friedmanchisquare(*y.T), [q, p])

    # Keep permutations with duplicate rank values. Their labels still differ.
    orders = np.array(list(permutations(range(k))))
    assignments = np.array(list(product(range(len(orders)), repeat=b)))
    totals = np.zeros((len(assignments), k))
    for i, row in enumerate(ranks):
        totals += row[orders[assignments[:, i]]]
    scores = np.sum((totals - b * center)**2, axis=1)
    hits = np.count_nonzero(scores >= d @ d)
    print("Hits, assignments, exact p", hits, len(scores), hits / len(scores))


if __name__ == "__main__":
    main()
