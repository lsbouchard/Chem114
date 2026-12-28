"""Compare a frozen-feature neural network with a physical resonance model."""

import numpy as np


def diamond114(seed=114):
    rng = np.random.default_rng(seed)
    f = np.arange(-14, 14.1, 0.5)

    def signal(u, g):
        def line(center):
            return 1 / (1 + 4 * ((f - center[:, None]) / g) ** 2)

        return line(u - 4) + 0.9 * line(u + 4)

    u = np.linspace(-2, 2, 501)
    X = signal(u, 4) + 0.025 * rng.normal(size=(len(u), len(f)))
    W = rng.normal(size=(len(f), 80)) / 3
    bias = rng.normal(size=80)

    def features(x):
        return np.column_stack((np.ones(len(x)), np.tanh(x @ W + bias)))

    H = features(X)
    w = np.linalg.solve(H.T @ H + 0.03 * np.eye(H.shape[1]), H.T @ u)
    grid = np.linspace(-6, 6, 1201)
    M = signal(grid, 4)
    out = []
    for low, high, width in ((-1.95, 1.95, 4), (3, 5, 4), (-1.95, 1.95, 6)):
        truth = np.linspace(low, high, 151)
        Z = signal(truth, width) + 0.025 * rng.normal(size=(len(truth), len(f)))
        learned = features(Z) @ w
        physical = grid[np.argmin(np.sum(M * M, axis=1) - 2 * Z @ M.T, axis=1)]
        err = np.column_stack((learned, physical)) - truth[:, None]
        out.append(np.r_[np.sqrt(np.mean(err**2, axis=0)), err.mean(axis=0)])
    out = np.array(out)
    assert np.isfinite(out).all() and np.max(out[:2, 1]) < 0.1
    return out


if __name__ == "__main__":
    print(
        "In range, shifted centers, wider dips. RMSE then bias, network then grid (MHz)."
    )
    print(diamond114())
