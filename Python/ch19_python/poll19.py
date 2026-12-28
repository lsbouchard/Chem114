"""Full coordinate poll. The path includes the initial point."""

import numpy as np


def poll19(f, x, lo, hi, h, tol):
    x = np.asarray(x, dtype=float)
    cost = f(x[None, :])[0]
    path = [np.r_[x, cost]]
    dirs = np.vstack([np.eye(len(x)), -np.eye(len(x))])
    while h > tol:
        X = x + h * dirs
        X = X[((X >= lo) & (X <= hi)).all(axis=1)]
        if len(X):
            values = f(X)
            i = values.argmin()
            if values[i] < cost:
                x, cost = X[i], values[i]
                path.append(np.r_[x, cost])
                continue
        h /= 2
    return x, cost, np.array(path)
