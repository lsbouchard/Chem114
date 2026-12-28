"""One-way ANOVA, simultaneous comparisons and a planned contrast."""

from itertools import combinations

import numpy as np
from scipy import stats


def comparisons(groups, labels):
    """Print simultaneous 95% intervals and adjusted p-values."""
    df = sum(len(x) - 1 for x in groups)
    mse = sum((len(x) - 1) * np.var(x, ddof=1) for x in groups) / df
    test = stats.f_oneway(*groups)
    print("ANOVA p, F, residual df, MSE", test.pvalue, test.statistic, df, mse)
    tukey = stats.tukey_hsd(*groups)
    ci = tukey.confidence_interval()
    print("Tukey–Kramer pair, lower, estimate, upper, adjusted p")
    for i, j in combinations(range(len(groups)), 2):
        print(f"{labels[i]} − {labels[j]}", ci.low[i, j], tukey.statistic[i, j],
              ci.high[i, j], tukey.pvalue[i, j])

    # SciPy uses randomized integration for Dunnett's test.
    dunnett = stats.dunnett(*groups[1:], control=groups[0], rng=114)
    limits = dunnett.confidence_interval()
    print("Dunnett pair, lower, estimate, upper, adjusted p")
    for i, group in enumerate(groups[1:]):
        change = np.mean(group) - np.mean(groups[0])
        print(f"{labels[i+1]} − {labels[0]}", limits.low[i], change,
              limits.high[i], dunnett.pvalue[i])
    return mse, df


def main():
    groups = [[4, 5, 6], [5, 6, 7], [8, 9, 10]]
    mse, df = comparisons(groups, ["A", "B", "C"])
    w = np.array([-1, 0.5, 0.5])
    contrast = np.mean(groups, axis=1) @ w
    se = np.sqrt(mse * (w @ w) / len(groups[0]))
    ci = contrast + np.array([-1, 1]) * stats.t.isf(0.025, df) * se
    print("Planned contrast, SE, interval", contrast, se, ci)


if __name__ == "__main__":
    main()
