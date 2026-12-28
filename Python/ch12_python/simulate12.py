"""Monte Carlo rejection rates and the effect of technical replication."""

import numpy as np
from scipy.stats import t


def rejection_rate(differences):
    n = differences.shape[0]
    statistic = np.sqrt(n) * differences.mean(axis=0) / differences.std(axis=0, ddof=1)
    return np.mean(abs(statistic) > t.isf(0.025, n - 1))


def main():
    labs, n = 100_000, 34
    noise = np.random.default_rng(114).standard_normal((n, labs))
    print("Effect, rejection rate, simulation SE")
    for delta in (0, 0.5):
        rate = rejection_rate(delta + noise)
        print(delta, rate, np.sqrt(rate * (1-rate) / labs))

    print("Replicates, SD of a batch mean, rejection rate for 24 batches")
    for r in (1, 4, 16):
        sd = np.sqrt(0.8**2 + 0.6**2 / r)
        print(r, sd, rejection_rate(0.5 + sd * noise[:24]))


if __name__ == "__main__":
    main()
