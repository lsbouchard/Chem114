"""Quadratic, weighted and Huber fits, then a parametric bootstrap."""

import numpy as np


def fit(design, y, weights=None):
    if weights is not None:
        root = np.sqrt(weights)
        design = design * root[:, None]
        y = y * root
    return np.linalg.lstsq(design, y, rcond=None)[0]


def main():
    x = np.arange(1, 6)
    y = np.array([2, 3.5, 5.5, 7.5, 10])
    design = np.column_stack((np.ones_like(x), x, x**2))
    b = fit(design, y)
    res = y - design @ b
    bw = fit(design[:, :2], y, np.array([1, 2, 1, 2, 1]))
    print("Quadratic coefficients, RSS, weighted line", b, res @ res, bw)

    # Huber regression by iteratively reweighted least squares.
    x = np.array([1, 2, 3, 4, 5, 4])
    y = np.array([2, 3, 5, 7, 8, 12])
    design = np.column_stack((np.ones_like(x), x))
    ols = b = fit(design, y)
    scale, k = 0.50, 1.5
    for _ in range(100):
        u = (y - design @ b) / scale
        weights = k / np.maximum(k, np.abs(u))
        new = fit(design, y, weights)
        change = np.linalg.norm(new - b)
        b = new
        if change < 1e-10 * (1 + np.linalg.norm(b)):
            break
    u = (y - design @ b) / scale
    assert np.linalg.norm(design.T @ np.clip(u, -k, k)) < 1e-7
    print("OLS and Huber coefficients", np.column_stack((ols, b)))

    t = np.array([0.2, 0.5, 1.1, 2, 6.2])
    rng = np.random.default_rng(114)
    delays = rng.exponential(t.mean(), (100_000, len(t)))
    tau = delays.mean(axis=1)
    rate = 1 / tau
    print("Lifetime bias and SE", tau.mean() - t.mean(), tau.std(ddof=1))
    print("Rate bias and SE", rate.mean() - 1/t.mean(), rate.std(ddof=1))


if __name__ == "__main__":
    main()
