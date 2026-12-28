"""Adjusted p-values in original order, optionally across independent rows."""

import numpy as np


def adjust12(p):
    """Adjust the last axis. Each row of a 2-D input defines one family."""
    p = np.asarray(p, dtype=float)
    if p.ndim not in (1, 2) or not p.size or not np.all((0 <= p) & (p <= 1)):
        raise ValueError("Supply a nonempty vector or matrix of p-values in [0, 1].")
    order = np.argsort(p, axis=-1)
    u = np.take_along_axis(p, order, axis=-1)
    m = p.shape[-1]
    i = np.arange(1, m + 1)
    bon = m * u
    holm = np.maximum.accumulate((m - i + 1) * u, axis=-1)
    bh = np.minimum.accumulate((m * u / i)[..., ::-1], axis=-1)[..., ::-1]
    by = np.sum(1 / i) * bh
    sorted_values = np.minimum(1, np.stack((bon, holm, bh, by), axis=-1))
    return np.take_along_axis(sorted_values, np.argsort(order)[..., None], axis=-2)


def main():
    print("Bonferroni, Holm, BH, BY")
    print(adjust12([0.02, 0.005, 0.01, 0.50]))


if __name__ == "__main__":
    main()
