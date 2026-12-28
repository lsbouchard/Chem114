"""Compression work with independent reading errors and a shared offset."""
import numpy as np
from scipy.integrate import trapezoid


def work26():
    V = np.array([2, 1.75, 1.5, 1.25, 1])
    p = np.array([50, 57, 67, 80, 100])
    W = -trapezoid(p, V)
    h = -np.diff(V)
    w = (np.r_[h, 0]+np.r_[0, h])/2
    u = np.hypot(np.linalg.norm(w), 2*w.sum())
    np.testing.assert_allclose([W, w @ p, trapezoid(p[::-1], V[::-1])], 69.75)
    assert np.isclose(u, np.sqrt(4.21875))
    print("Work and standard uncertainty", W, u)
    return W, u


if __name__ == "__main__":
    work26()
