"""Refit amplitude and baseline at each fixed decay rate."""

import numpy as np
from decay_fit import s, t, y
from scipy.optimize import brentq, minimize_scalar


def profile_rate(n):
    def Q(k):
        X = np.c_[np.exp(-k * t[:n]), np.ones(n)]
        fit = X @ np.linalg.lstsq(X, y[:n], rcond=None)[0]
        return np.sum(((y[:n] - fit) / s) ** 2)

    result = minimize_scalar(
        Q, bounds=(0.1, 2), method="bounded", options={"xatol": 1e-10}
    )
    k = result.x

    def gap(v):
        return Q(v) - result.fun - 3.84

    return k, result.fun, brentq(gap, 0.1, k), brentq(gap, k, 2)


if __name__ == "__main__":
    print("n, rate, chi-square, low, high")
    for n in (5, 9):
        print(n, *profile_rate(n))
