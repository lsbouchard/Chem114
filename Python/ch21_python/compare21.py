"""Nested validation for PLS. Pass a local MAT-file with NIR and octane
arrays for the optional fuel experiment, e.g. python compare21.py spectra.mat.
"""

import matplotlib.pyplot as plt
import numpy as np
from spectra21 import spectra21


def path(A, b, C, h):
    # PLS1 with explicit deflation learned only on training data.
    C = C - A.mean(0)
    A = A - A.mean(0)
    yhat = b.mean()
    b = b - yhat
    Z = []
    for _ in range(h):
        w = A.T @ b
        w = w / np.linalg.norm(w)
        t = A @ w
        p = (A.T @ t) / (t @ t)
        q = (t @ b) / (t @ t)
        tc = C @ w
        yhat = yhat + tc * q
        Z.append(yhat)
        A -= np.outer(t, p)
        C -= np.outer(tc, p)
        b -= t * q
    return np.column_stack(Z)


def compare21(fuel=None):
    if fuel:
        from scipy.io import loadmat

        data = loadmat(fuel, variable_names=["NIR", "octane"])
        X, y = data["NIR"], data["octane"].ravel()
        assert X.shape == (60, 401) and y.size == 60
        unit = "octane rating"
    else:
        X, y = [v[:60] for v in spectra21()[:2]]
        unit = "mM"
    rng = np.random.default_rng(114)
    outer = rng.permutation(60) % 5
    pick = np.zeros(5, dtype=int)
    z = np.full((60, 2), np.nan)
    for k in range(5):
        u = np.flatnonzero(outer != k)
        v = outer == k
        inner = rng.permutation(48) % 4
        cv = np.empty((48, 10))
        for j in range(4):
            i, o = u[inner != j], u[inner == j]
            cv[inner == j] = path(X[i], y[i], X[o], 10)
        pick[k] = 1 + np.mean((cv - y[u, None]) ** 2, axis=0).argmin()
        z[v, 0] = y[u].mean()
        z[v, 1] = path(X[u], y[u], X[v], pick[k])[:, -1]
    assert np.isfinite(z).all()
    rmse = np.sqrt(np.mean((z - y[:, None]) ** 2, axis=0))
    print("Counts", pick, "Outer RMSE, mean and PLS", unit, rmse)
    plt.scatter(y, z[:, 1], c=outer + 1)
    plt.plot(plt.xlim(), plt.xlim(), "k--")
    plt.axis("equal")
    plt.xlabel(f"Reference ({unit})")
    plt.ylabel(f"Held-out PLS ({unit})")
    plt.title("Color denotes outer fold")
    return dict(counts=pick, rmse=rmse, pred=z, reference=y, fold=outer + 1, X=X)


if __name__ == "__main__":
    import sys

    compare21(sys.argv[1] if len(sys.argv) > 1 else None)
    plt.show()
