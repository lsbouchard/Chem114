"""Choose the next instrument setting by expected improvement."""

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ndtr


def kernel(a, b):
    return 0.35**2 * np.exp(-0.5 * ((a[:, None] - b) / 0.14) ** 2)


if __name__ == "__main__":
    x = np.array([0, 0.24, 0.41, 0.87, 1])
    y = np.array([0.23, 0.69, 0.52, 0.76, 0.43])
    z = np.linspace(0, 1, 501)
    L = np.linalg.cholesky(kernel(x, x) + 0.03**2 * np.eye(len(x)))
    W = np.linalg.solve(L, kernel(x, z))
    mu = 0.4 + W.T @ np.linalg.solve(L, y - 0.4)
    sd = np.sqrt(np.maximum(0, 0.35**2 - np.sum(W**2, axis=0)))
    d = mu - y.max()
    u = d / np.maximum(sd, np.finfo(float).eps)
    ei = d * ndtr(u) + sd * np.exp(-u * u / 2) / np.sqrt(2 * np.pi)
    j, k = ei.argmax(), mu.argmax()
    print("EI optimum, mean, SD, EI", z[j], mu[j], sd[j], ei[j])
    print("Mean optimum and mean", z[k], mu[k])
    _, (a, b) = plt.subplots(2, 1, sharex=True, layout="constrained")
    a.plot(z, mu)
    a.fill_between(z, mu - 1.96 * sd, mu + 1.96 * sd, alpha=0.2)
    a.scatter(x, y)
    a.set_ylabel("Signal")
    b.plot(z, ei, z[j], ei[j], "o")
    b.set(xlabel="Setting", ylabel="Expected improvement")
    plt.show()
