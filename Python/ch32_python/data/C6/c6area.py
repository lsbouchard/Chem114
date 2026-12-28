"""Washer area (cm²) and thickness conversion (cm/mg)."""

import numpy as np


def c6area(dims, rho):
    D, d, h = np.array(dims) / 10
    if not (D > d > 0 and h > 0 and rho > 0):
        raise ValueError("Check washer dimensions and density")
    A = np.pi * (D + d) * ((D - d) / 2 + h)
    return A, 1e-3 * 143.091 / (15.999 * rho * A)
