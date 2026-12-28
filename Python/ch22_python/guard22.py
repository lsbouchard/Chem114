"""Test a spectral quality-control screen on three views."""

import matplotlib.pyplot as plt
import numpy as np
from ridge22 import ridge22
from spectra22 import spectra22


def guard22():
    X, y, wl, _, _, a = spectra22()
    A, C, T = np.split(X, [60, 90])
    mu = A.mean(0)
    _, s, V = np.linalg.svd(A - mu, full_matrices=False)
    W = V[:4].T
    scale = s[:4] / np.sqrt(59)

    def Q(Z):
        return np.sum(((Z - mu) - ((Z - mu) @ W) @ W.T) ** 2, axis=1)

    cut = Q(C).max()
    spike = T.copy()
    spike[:, wl == 541] += 0.25
    Z = np.vstack([T, spike, T + 0.35 * a])
    q = Q(Z).reshape(3, 30).T
    d = np.sum((((Z - mu) @ W) / scale) ** 2, axis=1).reshape(3, 30).T
    z = ridge22(A, y[:60], Z, 1e-4)[0].reshape(3, 30).T
    err = y[90:, None] - z
    accept = q <= cut
    count = accept.sum(0)
    rmse = np.sqrt(
        np.divide(
            (accept * err**2).sum(0), count, out=np.full(3, np.nan), where=count > 0
        )
    )
    print(
        "Cutoff, flagged, retained fraction and RMSE", cut, 30 - count, count / 30, rmse
    )
    _, (ax, bx) = plt.subplots(1, 2, layout="constrained")
    ax.semilogy(d, q, "o")
    ax.axhline(cut, ls="--", color="black")
    ax.set(xlabel="Squared score distance", ylabel="Squared residual length")
    ax.legend(["Original", "Spike", "Analyte-like"])
    bx.plot(np.arange(1, 31), err, "o")
    bx.axhline(0, color="black")
    bx.set(xlabel="Test vial", ylabel="Reference minus prediction (mM)")
    return dict(q=q, d=d, cut=cut, err=err)


if __name__ == "__main__":
    guard22()
    plt.show()
