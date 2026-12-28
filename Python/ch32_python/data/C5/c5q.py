"""Fraction of limiting reagent remaining at time t in seconds."""

import numpy as np


def c5q(t, a, b, k):
    t = np.asarray(t)
    if min(a, b, k) <= 0 or np.any(t < 0):
        raise ValueError("Check reaction inputs")
    d = abs(a - b)
    if d == 0:
        return 1 / (1 + a * k * t)
    z = d * k * t
    return d * np.exp(-z) / (d * np.exp(-z) - max(a, b) * np.expm1(-z))
