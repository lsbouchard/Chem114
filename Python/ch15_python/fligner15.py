"""Fligner–Killeen test using midranks of absolute deviations."""

import numpy as np
from scipy import stats

from spread15 import samples15


def fligner15(groups):
    samples = samples15(groups)
    n = np.array([len(x) for x in samples])
    distances = np.concatenate([abs(x - np.median(x)) for x in samples])
    if np.ptp(distances) == 0:
        raise ValueError("All distances are identical.")
    ranks = stats.rankdata(distances)
    scores = stats.norm.ppf(0.5 + 0.5 * ranks / (len(ranks) + 1))
    blocks = np.split(scores, np.cumsum(n)[:-1])
    means = np.array([block.mean() for block in blocks])
    statistic = np.sum(n * (means - scores.mean())**2) / scores.var(ddof=1)
    return statistic, stats.chi2.sf(statistic, len(n)-1), means, ranks


def main():
    groups = [[98, 99, 100, 101, 102], [98, 100, 102, 104, 106]]
    print("Statistic, p, group mean scores, ranks", fligner15(groups))


if __name__ == "__main__":
    main()
