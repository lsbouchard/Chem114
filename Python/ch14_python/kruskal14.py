"""Exact Kruskal–Wallis test followed by pairwise tests with Holm adjustment."""

from itertools import combinations

import numpy as np
from scipy import stats


def main():
    # Each row here is a catalyst.
    groups = np.array([[21, 22, 23], [23, 24, 25], [26, 27, 28]])
    ranks = stats.rankdata(groups)
    sums = ranks.reshape(3, 3).sum(axis=1)
    denom = 3 * ranks.var(ddof=1)

    def score(a, b, c):
        return ((a-15)**2 + (b-15)**2 + (c-15)**2) / denom

    h = score(*sums)
    p_chi = stats.chi2.sf(h, 2)
    null = []
    indices = set(range(9))
    for first in combinations(range(9), 3):
        a = ranks[list(first)].sum()
        for second in combinations(sorted(indices.difference(first)), 3):
            b = ranks[list(second)].sum()
            null.append(score(a, b, 45-a-b))
    p_exact = np.mean(np.asarray(null) >= h - 1e-12)
    print("Rank sums, H, exact and asymptotic p", sums, h, p_exact, p_chi)
    assert len(null) == 1680 and abs(np.mean(null) - 2) < 1e-12
    np.testing.assert_allclose(stats.kruskal(*groups), [h, p_chi])

    # Recompute the ranks within each pair of catalysts.
    sets = np.array(list(combinations(range(6), 3)))
    p = []
    for i, j in combinations(range(3), 2):
        r = stats.rankdata(groups[[i, j]])
        offsets = np.abs(r[sets].sum(axis=1) - 10.5)
        p.append(np.mean(offsets >= abs(r[:3].sum() - 10.5)))
    order = np.argsort(p)
    adjusted = np.empty(3)
    adjusted[order] = np.minimum(1, np.maximum.accumulate([3, 2, 1] * np.sort(p)))
    print("Pairs 1–2, 1–3, 2–3. Raw and Holm p")
    print(np.column_stack((p, adjusted)))


if __name__ == "__main__":
    main()
