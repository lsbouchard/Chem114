"""Refine peak centers from three neighboring samples. Rows count from 1."""

import numpy as np


def s2pick(a, rows):
    i = np.array(rows) - 1
    if i.min() < 1 or i.max() >= len(a) - 1:
        raise ValueError("Use interior points")
    grid = a[i, 0]
    nu = grid.copy()
    for j, k in enumerate(i):
        x, y = a[k - 1 : k + 2].T
        p = np.polyfit(x - grid[j], y, 2)
        nu[j] -= p[1] / (2 * p[0])
    return nu, grid
