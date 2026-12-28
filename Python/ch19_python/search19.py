"""Stochastic searches with a common budget of evaluated points."""

import numpy as np


def search19(method, f, lo, hi, N, seed, cfg=None):
    """Evaluate f on rows. Return best point, running record and trial history.

    History columns are coordinates, objective and current state cost (SA only).
    """
    rng = np.random.default_rng(seed)
    lo, hi = np.asarray(lo), np.asarray(hi)
    span = hi - lo
    d = len(lo)
    assert np.all(span > 0) and N >= 1
    H = np.full((N, d + 2), np.nan)
    if method == "sa":
        temp, alpha, s = cfg if cfg is not None else (12, 0.999, 0.4)
        assert temp > 0 and 0 < alpha <= 1 and s != 0
        x = rng.uniform(lo, hi)
        fx = f(x[None, :])[0]
        H[0] = [*x, fx, fx]
        for j in range(1, N):
            dx = s * rng.normal(size=d) if s > 0 else rng.uniform(s, -s, d)
            z = hi - abs((x + dx - lo) % (2 * span) - span)
            fz = f(z[None, :])[0]
            log_u = np.log1p(-rng.random())
            if fz <= fx or log_u * temp < fx - fz:
                x, fx = z, fz
            H[j] = [*z, fz, fx]
            temp = max(np.finfo(float).tiny, temp * alpha)
    else:
        assert method in ("pso", "ga")
        swarm = method == "pso"
        if cfg is None:
            cfg = (50, 0.7, 1.5, 1.5) if swarm else (50, 0.8, 0.01)
        m = int(cfg[0])
        assert N % m == 0
        X = rng.uniform(lo, hi, (m, d))
        Y = f(X)
        H[:m, : d + 1] = np.c_[X, Y]
        V = np.zeros_like(X)
        P, L = X.copy(), Y.copy()
        for j in range(m, N, m):
            if swarm:
                G = P[L.argmin()]
                V = (
                    cfg[1] * V
                    + cfg[2] * rng.random((m, d)) * (P - X)
                    + cfg[3] * rng.random((m, d)) * (G - X)
                )
                Z = X + V
                X = np.clip(Z, lo, hi)
                V[X != Z] = 0
            else:
                # Two independent size-two tournaments per child.
                a, b = rng.integers(m, size=(2, 2 * m))
                winners = np.where(Y[b] < Y[a], b, a)
                A, D = np.split(X[winners], 2)
                mix = rng.random((m, 1)) < cfg[1]
                Z = A + mix * rng.uniform(-0.25, 1.25, (m, d)) * (D - A)
                flip = rng.random((m, d)) < cfg[2]
                X = np.clip(np.where(flip, rng.uniform(lo, hi, (m, d)), Z), lo, hi)
            Y = f(X)
            H[j : j + m, : d + 1] = np.c_[X, Y]
            if swarm:
                win = Y < L
                L[win], P[win] = Y[win], X[win]
    assert np.isfinite(H[:, d]).all()
    return H[H[:, d].argmin(), :d], np.minimum.accumulate(H[:, d]), H
