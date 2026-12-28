"""Profile a decay rate on [0.1, 2] per second."""

import numpy as np
from scipy.optimize import minimize_scalar


def profile(t, y, s, k):
    X = np.c_[np.exp(-k * t), np.ones_like(t)]
    ac = np.linalg.lstsq(X, y, rcond=None)[0]
    e = y - X @ ac
    return e @ e / s**2, ac, e


def rate20(t, y, s):
    t, y = np.ravel(t), np.ravel(y)

    def Q(k):
        return profile(t, y, s, k)[0]

    grid = np.linspace(0.1, 2, 101)
    v = np.array([Q(k) for k in grid])
    idx = np.flatnonzero((v[1:-1] <= v[:-2]) & (v[1:-1] < v[2:])) + 1
    candidates = [grid[0], grid[-1]]
    for j in idx:
        r = minimize_scalar(
            Q,
            bounds=(grid[j - 1], grid[j + 1]),
            method="bounded",
            options={"xatol": 1e-11},
        )
        candidates.append(r.x)
    k = min(candidates, key=Q)
    q, ac, e = profile(t, y, s, k)
    b = np.array([ac[0], k, ac[1]])
    a = np.exp(-k * t)
    J = np.c_[-a, b[0] * t * a, -np.ones_like(t)] / s
    T = np.linalg.qr(J)[1]
    if np.linalg.cond(T) > 1e10:
        raise ValueError("Check rank and units")
    W = np.linalg.inv(T)
    V = W @ W.T
    H = J.T @ J
    H[0, 1] += e @ (t * a) / s**2
    H[1, 0] = H[0, 1]
    H[1, 1] -= b[0] * e @ (t * t * a) / s**2
    return b, q, V, H, J, e
