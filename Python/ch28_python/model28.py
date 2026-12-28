"""Decay residuals, Jacobian, and exact Hessian of half chi-square."""
import numpy as np


def model28(p, t, y, s):
    p = np.asarray(p)
    assert t.ndim == 1 and t.shape == y.shape == s.shape
    assert np.isfinite([t, y, s]).all() and np.all(s>0) and np.all(t>=0)
    assert p.shape == (3,) and np.isfinite(p).all() and p[1]>0
    A, b, C = p
    u = np.exp(-t/b)
    r = (y-A*u-C)/s
    v = u*t/b**2
    J = -np.column_stack([u, A*v, np.ones(t.size)])/s[:, None]
    H = J.T @ J
    h = r @ (v/s)
    H[0, 1] -= h
    H[1, 0] -= h
    H[1, 1] -= r @ (A*v*(t/b**2-2/b)/s)
    return r, J, H
