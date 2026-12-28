"""Train a 4 by 4 Kohonen map of the 60 development spectra."""

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial.distance import cdist
from spectra23 import spectra23

if __name__ == "__main__":
    X, y = [v[:60] for v in spectra23()[:2]]
    rng = np.random.default_rng(114)
    r = np.indices((4, 4)).reshape(2, -1).T
    W = X[rng.choice(60, 16, replace=False)]
    for f in np.linspace(0, 1, 100):
        eta = 0.3 * (0.03 / 0.3) ** f
        width = 2 * (0.45 / 2) ** f
        for x in rng.permutation(X):
            b = np.sum((W - x) ** 2, axis=1).argmin()
            h = np.exp(-np.sum((r - r[b]) ** 2, axis=1) / (2 * width**2))
            W += eta * h[:, None] * (x - W)
    D = cdist(X, W)
    win = D.argmin(1)
    hits = np.bincount(win, minlength=16)
    level = np.divide(
        np.bincount(win, weights=y, minlength=16),
        hits,
        out=np.full(16, np.nan),
        where=hits > 0,
    )
    assert hits.sum() == 60
    print("Empty nodes, mean distance", (hits == 0).sum(), D.min(1).mean())
    plt.imshow(hits.reshape(4, 4))
    plt.colorbar()
    plt.title("Vials per node")
    plt.show()
