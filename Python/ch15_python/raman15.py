"""Exact randomization of two balanced groups of Raman offsets."""

from itertools import combinations

import numpy as np

from precision15 import PEAKS
from spread15 import spread15


def main():
    x = np.concatenate(PEAKS)
    # Row zero is the observed assignment. Recenter after every reassignment.
    sets = np.array(list(combinations(range(16), 8)))
    left = x[sets]
    right = x[sets[::-1]]  # complements occur in reverse lexicographic order
    assert np.all(np.sort(np.column_stack((sets, sets[::-1]))) == np.arange(16))
    for center in (np.mean, np.median):
        a = abs(left - center(left, axis=1, keepdims=True))
        b = abs(right - center(right, axis=1, keepdims=True))
        # For two groups the ANOVA F equals the squared pooled t statistic.
        se2 = (a.var(axis=1, ddof=1) + b.var(axis=1, ddof=1)) / 8
        f = (a.mean(axis=1) - b.mean(axis=1))**2 / se2
        observed = spread15(PEAKS, center)[0]
        assert abs(f[0] - observed) < 1e-10
        hits = np.count_nonzero(f >= observed - 1e-10)
        print(center.__name__, "hits, assignments, exact p", hits, len(f), hits / len(f))


if __name__ == "__main__":
    main()
