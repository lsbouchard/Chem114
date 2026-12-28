"""Simulate 50,000 independent screens of 20 dyes each."""

import numpy as np
from scipy.stats import norm

from adjust12 import adjust12


def main():
    labs, m, nulls = 50_000, 20, 16
    z = np.random.default_rng(114).standard_normal((labs, m))
    z[:, nulls:] += 3.5
    p = 2 * norm.sf(abs(z))
    # Rows are screens, columns are tests, final axis indexes methods.
    hit = np.concatenate((p[..., None], adjust12(p)), axis=-1) <= 0.05
    false = hit[:, :nulls].sum(axis=1)
    true = hit[:, nulls:].sum(axis=1)
    fdp = false / np.maximum(false + true, 1)
    print("Raw, Bonferroni, Holm, BH, BY")
    print("FWER", (false > 0).mean(axis=0))
    print("FDR", fdp.mean(axis=0))
    print("Power", true.mean(axis=0) / (m - nulls))
    print("Monte Carlo SE of FDR", fdp.std(axis=0, ddof=1) / np.sqrt(labs))


if __name__ == "__main__":
    main()
