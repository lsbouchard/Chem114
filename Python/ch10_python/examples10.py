"""Weighted calibration by QR factorization and Deming regression."""

import numpy as np


def main():
    x = np.arange(5)
    y = np.array([0.14, 1.03, 2.11, 3.18, 4.85])
    sd = np.array([0.05, 0.05, 0.10, 0.10, 0.60])
    design = np.column_stack((np.ones_like(x), x))
    u, r = np.linalg.qr(design / sd[:, None])
    b = np.linalg.solve(r, u.T @ (y / sd))
    k = np.linalg.solve(r, np.eye(2))
    cov = k @ k.T
    z = (y - design @ b) / sd
    print("Coefficients, SEs, chi-square", b, np.sqrt(cov.diagonal()), z @ z)
    print("Covariance matrix", cov)

    x, y = np.arange(1, 6), np.array([1, 3, 2, 5, 4])
    ratio = 1.0
    u, v = x - x.mean(), y - y.mean()
    sxy = u @ v
    assert sxy != 0
    d = v @ v - ratio * (u @ u)
    h = np.hypot(d, 2 * np.sqrt(ratio) * sxy)
    # Choose the branch that avoids cancellation.
    slope = 2 * ratio * sxy / (h-d) if d < 0 else (d+h) / (2*sxy)
    print("Deming intercept and slope", y.mean() - slope * x.mean(), slope)


if __name__ == "__main__":
    main()
