"""Compare two spread tests and vary the largest Raman offset."""

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

from bartlett15 import bartlett15
from fligner15 import fligner15
from precision15 import HEAT, RATES, PEAKS


def compare(groups):
    n = [len(x) for x in groups]
    s2 = [np.var(x, ddof=1) for x in groups]
    b, pb, _ = bartlett15(n, s2)
    k, pk, _, _ = fligner15(groups)
    return b, pb, k, pk


def main():
    cells = [[-7, -5, -4, -2, -1, 0, 0, 1, 2, 3, 5, 8],
             [-6, -4, -3, -1, 1, 2, 2, 4, 5, 6, 8, 10],
             [-22, -15, -11, -8, -4, -1, 2, 6, 9, 14, 19, 23]]
    print("Dataset, Bartlett B and p, Fligner–Killeen K and p")
    for name, groups in [("Cells", cells), ("Heat", HEAT), ("Rates", RATES), ("Peaks", PEAKS)]:
        groups = [np.asarray(x, dtype=float) for x in groups]
        b, pb, k, pk = compare(groups)
        print(name, b, pb, k, pk)
        np.testing.assert_allclose([b, pb], stats.bartlett(*groups), atol=1e-10)
        np.testing.assert_allclose([k, pk], stats.fligner(*groups), atol=1e-10)

    offsets = np.arange(10, 51)
    results = np.array([compare([PEAKS[0], PEAKS[1][:-1] + [last]]) for last in offsets])
    plt.plot(offsets, results[:, 0], label="Bartlett", color="teal")
    plt.plot(offsets, results[:, 2], label="Fligner–Killeen", color="#664291")
    plt.xlabel("Largest offset (0.1 cm⁻¹)")
    plt.ylabel("Test statistic")
    plt.legend()
    plt.show()


if __name__ == "__main__":
    main()
