"""Compare mean-centered and median-centered tests on three datasets."""

import numpy as np
from scipy import stats

from spread15 import spread15


HEAT = [[98, 99, 100, 101, 102], [98, 100, 102, 104, 106]]
RATES = [[18, 19, 20, 20, 20, 20, 21, 22],
         [21, 22, 22, 23, 24, 24, 25], [15, 21, 26, 31, 37]]
PEAKS = [[-2, -1, -1, 0, 0, 1, 1, 2], [-2, -1, -1, 0, 0, 1, 9, 10]]


def main():
    print("Dataset, center, F, numerator df, denominator df, p")
    for label, groups in [("Heat", HEAT), ("Rates", RATES), ("Peaks", PEAKS)]:
        for center in (np.mean, np.median):
            f, df, p, _ = spread15(groups, center)
            print(label, center.__name__, f, *df, p)
            test = stats.levene(*groups, center=center.__name__)
            np.testing.assert_allclose([f, p], test, atol=1e-10)


if __name__ == "__main__":
    main()
