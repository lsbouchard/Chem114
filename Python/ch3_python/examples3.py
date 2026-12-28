"""Compare a Poisson mass with normal bin areas and verify a Welch interval."""

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

from welch3 import welch3


def main():
    rate = 10
    k = np.arange(27)
    mass = stats.poisson.pmf(k, rate)
    edges = np.arange(28) - 0.5
    approx = np.diff(stats.norm.cdf(edges, rate, np.sqrt(rate)))
    print("Mass at 10, normal bin area, totals through 26")
    print(mass[10], approx[10], mass.sum(), approx.sum())
    plt.bar(k, mass, label="Poisson", color="teal")
    plt.plot(k, approx, "o-", label="Normal bin area", color="darkorange")
    plt.xlabel("Count")
    plt.ylabel("Probability")
    plt.legend()

    x, y, result = welch3()
    test = stats.ttest_ind(x, y, equal_var=False)
    print("Independent classes", result)
    np.testing.assert_allclose([test.statistic, test.df, test.pvalue],
                               [result["t"], result["df"], result["p"]])
    np.testing.assert_allclose(test.confidence_interval(), result["ci"])
    assert abs(result["change"] - 11.69292) < 1e-10
    plt.show()


if __name__ == "__main__":
    main()
