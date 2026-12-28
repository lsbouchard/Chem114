"""Parametric simulation at the nine-point fit."""

import matplotlib.pyplot as plt
import numpy as np
from lab20 import s, t, y
from rate20 import rate20


def repeat20(M=4000):
    rng = np.random.default_rng(114)
    b, _, V, *_ = rate20(t, y, s)
    mu = b[0] * np.exp(-b[1] * t) + b[2]
    Z = np.zeros((M, 3))
    changes = np.zeros(M)
    for j in range(M):
        Z[j], *_, e = rate20(t, mu + s * rng.normal(size=t.size), s)
        changes[j] = np.sum(e[:-1] * e[1:] < 0)
    print(
        "Mean, empirical SD, fitted SE",
        np.c_[Z.mean(0), Z.std(0, ddof=1), np.sqrt(V.diagonal())],
    )
    print(np.corrcoef(Z.T))
    print("Eight sign changes", sum(changes == 8), np.mean(changes == 8))
    print("At a boundary", np.isin(Z[:, 1], [0.1, 2]).sum())
    _, (a, b) = plt.subplots(1, 2, layout="constrained")
    a.scatter(Z[:, 1], Z[:, 2], s=5)
    a.set(xlabel="Rate (1/s)", ylabel="Baseline (mV)")
    b.hist(changes, np.arange(-0.5, 9))
    b.set(xlabel="Residual sign changes", ylabel="Traces")
    return Z, changes


if __name__ == "__main__":
    repeat20()
    plt.show()
