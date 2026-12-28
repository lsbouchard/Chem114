"""Synthetic spectra of 120 vials with three scans per vial. Group indices start at zero."""

import numpy as np
from scipy.spatial.distance import cdist


def spectra23():
    rng = np.random.default_rng(114)
    n = 120
    wl = np.arange(400, 581, 3)
    a = 0.32 * np.exp(-0.5 * ((wl - 466) / 13) ** 2)
    b = 0.26 * np.exp(-0.5 * ((wl - 487) / 18) ** 2)
    y = rng.uniform(0.2, 2, n)
    z = rng.uniform(0, 2, n)
    base = rng.normal(0.07, 0.018, (n, 1))
    tilt = rng.normal(0, 0.03, (n, 1))
    X0 = np.outer(y, a) + np.outer(z, b) + base + tilt * (wl - 490) / 90
    P = np.exp(-0.5 * ((wl - np.arange(406, 575, 12)[:, None]) / 5) ** 2)
    X0 += 0.025 * rng.normal(size=(n, len(P))) @ P
    group = np.repeat(np.arange(n), 3)
    S = X0[group] + 0.004 * rng.normal(size=(3 * n, len(wl)))
    X = S.reshape(n, 3, -1).mean(1)
    return X, y, wl, S, group, a


def nearest(S, g):
    """Closest training vial for each scan with scan-level and vial-level folds."""
    d = cdist(S, S)
    return np.column_stack(
        [
            g[np.where(f[:, None] == f, np.inf, d).argmin(1)]
            for f in (np.arange(len(g)) % 3, g % 3)
        ]
    )
