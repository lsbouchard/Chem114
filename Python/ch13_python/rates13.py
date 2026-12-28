"""Catalytic rates under three conditions with unequal variances."""

import numpy as np
from scipy.stats import ttest_ind

from games13 import games13
from welch13 import welch13


def main():
    groups = [[18, 19, 20, 20, 20, 20, 21, 22],
              [21, 22, 22, 23, 24, 24, 25], [15, 21, 26, 31, 37]]
    n = [len(x) for x in groups]
    y = [np.mean(x) for x in groups]
    s2 = [np.var(x, ddof=1) for x in groups]
    print("Welch F, df, p", welch13(n, y, s2))
    table = games13(n, y, s2)
    print("j, i, difference j-i, SE, df, lower, upper, adjusted p")
    print(table)
    test = ttest_ind(groups[1], groups[0], equal_var=False)
    assert abs(test.df - table[0, 4]) < 1e-9
    assert abs(test.statistic - table[0, 2] / table[0, 3]) < 1e-9


if __name__ == "__main__":
    main()
