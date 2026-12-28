"""Check the gradient of a small tanh network and track validation error."""

import matplotlib.pyplot as plt
import numpy as np


def net(p, x, y, train):
    H = np.tanh(x[:, None] * p[:8] + p[8:16])
    w = p[16:24]
    z = H @ w + p[24]
    r = (z - y) * train / train.sum()
    delta = np.outer(r, w) * (1 - H**2)
    return z, np.r_[x @ delta, delta.sum(0), r @ H, r.sum()]


if __name__ == "__main__":
    rng = np.random.default_rng(114)
    x = np.linspace(-1, 1, 61)
    y = np.exp(-4 * x * x) + 0.04 * rng.normal(size=x.shape)
    train = np.arange(1, 62) % 3 != 0
    p = np.r_[
        0.8 * rng.normal(size=8), 0.1 * rng.normal(size=8), 0.2 * rng.normal(size=8), 0
    ]
    curve = np.zeros((2501, 2))

    def loss(b):
        z, _ = net(b, x, y, train)
        return np.mean((z[train] - y[train]) ** 2) / 2

    for j in range(2501):
        z, G = net(p, x, y, train)
        curve[j] = [np.mean((y[v] - z[v]) ** 2) for v in (train, ~train)]
        if j == 0:
            fd = np.array(
                [(loss(p + d) - loss(p - d)) / 2e-5 for d in 1e-5 * np.eye(len(p))]
            )
            print("Maximum gradient discrepancy", max(abs(fd - G)))
            assert max(abs(fd - G)) < 1e-7
        if j < 2500:
            p -= 0.1 * G
    print("Initial and final errors", curve[[0, -1]])
    _, (a, b) = plt.subplots(1, 2, layout="constrained")
    a.plot(x, y, "o", x, z)
    a.set(xlabel="Setting", ylabel="Response")
    b.semilogy(curve)
    b.legend(["Training", "Validation"])
    b.set(xlabel="Updates", ylabel="MSE")
    plt.show()
