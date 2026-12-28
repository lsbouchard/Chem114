"""Decay fit, profile limits and the value of another reading."""

import matplotlib.pyplot as plt
import numpy as np
from rate20 import profile, rate20
from scipy.optimize import brentq

t = np.array([0, 0.5, 1, 1.5, 2, 3, 4, 6, 8])
y = np.array([1.310, 0.975, 0.772, 0.566, 0.481, 0.283, 0.222, 0.127, 0.120])
s = 0.015


def compare(t, y):
    b, q, V, H, J, e = rate20(t, y, s)
    u = np.sqrt(V.diagonal())
    print(
        "Estimate, GN and observed SE",
        np.c_[b, u, np.sqrt(np.linalg.inv(H).diagonal())],
    )
    print("Fixed-others rate SE", 1 / np.linalg.norm(J[:, 1]))
    print("Chi-square, covariance, correlation", q, V, V / np.outer(u, u), sep="\n")
    assert max(abs(J.T @ (e / s))) < 1e-3 and min(np.linalg.eigvalsh(H)) > 0

    def gap(k):
        return profile(t, y, s, k)[0] - q - 3.841458820694

    print("Profile limits", brentq(gap, 0.1, b[1]), brentq(gap, b[1], 2))
    print("Local limits", b[1] + np.array([-1, 1]) * 1.959963985 * u[1])

    def F(z):
        return np.sum(((y - z[0] * np.exp(-z[1] * t) - z[2]) / s) ** 2) / 2

    D = np.eye(3) * 1e-5
    fd = np.array(
        [
            [
                (F(b + a + c) - F(b + a - c) - F(b - a + c) + F(b - a - c)) / 4e-10
                for c in D
            ]
            for a in D
        ]
    )
    assert np.linalg.norm(H - fd) / np.linalg.norm(H) < 1e-6
    return b, V, J


def main():
    compare(t[:5], y[:5])
    b, V, J = compare(t, y)

    def g(x):
        a = np.exp(-b[1] * x)
        return np.array([a, -b[0] * x * a, 1.0])

    for x in [0, 1, 2, 8]:
        d = g(x)
        w = d @ V @ d
        print(
            x,
            b[0] * d[0] + b[2],
            np.sqrt(w),
            np.sqrt(w + s * s),
            np.sqrt(d**2 @ V.diagonal()),
        )
    times = np.linspace(0, 8, 801)
    U = np.zeros_like(times)
    for i, x in enumerate(times):
        d = g(x)
        B = V - np.outer(V @ d, d @ V) / (s * s + d @ V @ d)
        U[i] = np.sqrt(B[1, 1])
        assert (
            np.linalg.norm(B - np.linalg.inv(J.T @ J + np.outer(d, d) / s**2)) < 1e-12
        )
    print("Time and updated SE", times[U.argmin()], U.min(), U[0], U[-1])
    x = np.array([1, 2, 4])
    for X, z in [
        (np.c_[np.ones(5), np.arange(5)], [0.15, 0.32, 0.57, 0.72, 0.99]),
        (np.c_[x * x, x + 2 / x], [2.1, 2.32, 4.44]),
    ]:
        p = np.linalg.lstsq(X, z, rcond=None)[0]
        print(X.T @ X, X.T @ z, p, np.sum((z - X @ p) ** 2))
    print(0.04**2 * np.linalg.inv(X.T @ X))
    _, (ax, bx) = plt.subplots(1, 2, layout="constrained")
    ax.plot(t, y, "o", times, b[0] * np.exp(-b[1] * times) + b[2])
    ax.set(xlabel="Time (s)", ylabel="Voltage (mV)")
    bx.plot(times, U)
    bx.set(xlabel="Extra reading time (s)", ylabel="Updated rate SE (1/s)")
    plt.show()


if __name__ == "__main__":
    main()
