"""Levene and Brown–Forsythe tests as ANOVA of absolute distances."""

import numpy as np
from scipy.stats import f


def samples15(groups):
    """Check the common input requirements of the spread tests."""
    if len(groups) < 2:
        raise ValueError("At least two samples are required.")
    samples = []
    for group in groups:
        if not np.isrealobj(group):
            raise ValueError("Observations must be real.")
        x = np.asarray(group, dtype=float)
        if x.ndim != 1 or len(x) < 2 or not np.isfinite(x).all():
            raise ValueError("Supply vectors with at least two finite values each.")
        samples.append(x)
    return samples


def spread15(groups, center=np.mean):
    if center not in (np.mean, np.median):
        raise ValueError("Use numpy.mean or numpy.median.")
    samples = samples15(groups)
    n = np.array([len(x) for x in samples])
    distances = [abs(x - center(x)) for x in samples]
    means = np.array([z.mean() for z in distances])
    within = sum(np.sum((z - m)**2) for z, m in zip(distances, means))
    if within <= 0:
        raise ValueError("No within-group variation in distances.")
    grand = np.average(means, weights=n)
    between = np.sum(n * (means - grand)**2)
    df = (len(samples) - 1, n.sum() - len(samples))
    statistic = (between / df[0]) / (within / df[1])
    return statistic, df, f.sf(statistic, *df), means


def main():
    groups = [[98, 99, 100, 101, 102], [98, 100, 102, 104, 106]]
    for center in (np.mean, np.median):
        print(center.__name__, "F, df, p, mean distances", spread15(groups, center))


if __name__ == "__main__":
    main()
