"""Compare nearest neighbors using one, two or all wavelength bands."""

import numpy as np
from scipy.spatial.distance import cdist
from spectra23 import spectra23

if __name__ == "__main__":
    X, y, wl, *_ = spectra23()
    X, y = X[:60], y[:60]
    gap = np.zeros((60, 3))
    for j, mask in enumerate([wl == 466, np.isin(wl, [466, 487]), wl > 0]):
        Z = X[:, mask]
        D = cdist(Z, Z)
        np.fill_diagonal(D, np.inf)
        gap[:, j] = abs(y - y[D.argmin(1)])
    print("Mean concentration gaps", gap.mean(0))
    print("Improvements with two bands", sum(gap[:, 1] < gap[:, 0]))
