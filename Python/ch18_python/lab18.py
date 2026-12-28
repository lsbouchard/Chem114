"""Frequency ambiguity, surrogate search and bounded local searches."""

import matplotlib.pyplot as plt
import numpy as np
from frequency18 import frequency18
from poll18 import poll18
from scipy.optimize import brentq
from scipy.spatial.distance import cdist


def grid(v):
    # Keep the ordering of a column-major meshgrid for tied candidates.
    y, x = np.meshgrid(v, v)
    return np.c_[x.ravel(), y.ravel()]


def surrogate(explore):
    def f(X):
        x, y = X.T
        return np.sin(x) * np.cos(y) + (x * x + y * y) / 100

    pool = grid(np.arange(-40, 41) / 20)
    S = np.array([[-2, -2], [-2, 2], [2, -2], [2, 2], [0, 0]])
    for n in range(5, 30):
        D = cdist(pool, S)
        K = np.exp(-(cdist(S, S) ** 2) / 2)
        w = np.linalg.solve(K + 1e-8 * np.eye(n), f(S))
        pred = np.exp(-(D**2) / 2) @ w
        distance = D.min(axis=1)
        score = pred - 0.2 * distance
        if explore and (n - 4) % 4 == 0:
            score = -distance
        score[distance < 1e-9] = np.inf
        S = np.vstack([S, pool[score.argmin()]])
    return S, f(S)


def main():
    t = np.arange(12)
    y = np.array(
        [1.03, 0.62, -0.49, -0.44, 0.54, 1.03, 0.20, -0.63, -0.08, 0.94, 0.77, -0.40]
    )
    T, _ = frequency18(t, y)
    W, _ = frequency18(np.r_[t, 0.5], np.r_[y, 1.02])
    print(
        "Frequency candidates before and after the extra measurement",
        T[:4],
        W[:4],
        sep="\n",
    )
    assert abs(T[0, 1] - T[1, 1]) < 1e-8 and abs(W[0, 0] - 0.219032) < 1e-6

    def h(x):
        return 4 * np.sin(2 * x) + 5 * np.log(2 * x * x) - 1000 + x * x * np.exp(5 * x)

    u = brentq(
        lambda x: np.cos(2 * x) - x * np.sin(2 * x), 32 * np.pi, 32 * np.pi + 0.05
    )
    v = 63 * np.pi / 2
    print(brentq(h, 1, 2), u, v, u * u * np.cos(2 * u) * np.cos(2 * v))
    X = np.c_[np.ones(5), [95, 85, 80, 70, 60]]
    print(np.linalg.lstsq(X, [85, 95, 70, 65, 70], rcond=None)[0])

    def p(X):
        return ((X - [3, -2]) ** 2).sum(axis=1)

    _, val, path = poll18(p, [0, 0], -5, 5, 1, 1e-6)
    assert val == 0
    print(path)
    plt.plot(path[:, 0], path[:, 1], "o-")
    plt.axis("equal")
    plt.xlabel("x")
    plt.ylabel("y")
    for explore in (False, True):
        S, Y = surrogate(explore)
        print("Surrogate", S[Y.argmin()], Y.min())
    assert Y.min() < -0.975

    def himmel(X):
        x, y = X.T
        return (x * x + y - 11) ** 2 + (x + y * y - 7) ** 2

    for start in [[-4, -4], [-4, 4], [4, -3], [4, 4]]:
        z, c, _ = poll18(himmel, start, -5, 5, 0.5, 1e-9)
        print("Himmelblau", z, c)

    def egg(X):
        x, y = X.T
        return -(y + 47) * np.sin(np.sqrt(abs(x / 2 + y + 47))) - x * np.sin(
            np.sqrt(abs(x - y - 47))
        )

    Z = grid(np.arange(-512, 513, 16))
    keep, results = [], []
    for j in egg(Z).argsort():
        if any(np.linalg.norm(z - Z[j]) < 64 for z in keep):
            continue
        keep.append(Z[j])
        z, c, _ = poll18(egg, Z[j], -512, 512, 8, 1e-6)
        results.append([*z, c])
        if len(keep) == 12:
            break
    print("Eggholder", np.array(sorted(results, key=lambda row: row[-1])), sep="\n")
    assert np.min(np.array(results)[:, 2]) < -959
    plt.show()


if __name__ == "__main__":
    main()
