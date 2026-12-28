"""Hold out each acquisition day once."""

import numpy as np


def win(u, v):
    d = u[:, None] - v
    return np.mean((d > 0) + 0.5 * (d == 0))


if __name__ == "__main__":
    X = np.array(
        [[10, 12, 14, 15], [13, 14, 15, 16], [8, 10, 12, 14], [10, 14, 13, 16]]
    )
    Y = np.tile([0, 0, 1, 1], (4, 1))
    flags = np.zeros_like(Y, dtype=bool)
    areas = []
    for j in range(4):
        train = np.arange(4) != j
        Z, L = X[train], Y[train]
        cut = (Z[L == 0].mean() + Z[L == 1].mean()) / 2
        flags[j] = X[j] >= cut
        areas.append(win(X[j, 2:], X[j, :2]))
        print("Cut, errors, area", cut, np.sum(flags[j] != Y[j]), areas[-1])
    print(
        "Accuracy, mean area, pooled area",
        np.mean(flags == Y),
        np.mean(areas),
        win(X[Y == 1], X[Y == 0]),
    )
