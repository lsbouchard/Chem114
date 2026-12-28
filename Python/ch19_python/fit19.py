"""Hybrid searches for Problems 197, 198 and 200."""

import matplotlib.pyplot as plt
import numpy as np
from bench19 import banana
from local19 import local19
from poll19 import poll19
from scipy.optimize import minimize, minimize_scalar
from search19 import search19


def fa(X):
    x, y = X.T
    return x * np.sin(5 * np.sin(y)) - y * np.sin(5 * np.sin(x))


def fb(X):
    x, y = X.T
    return -abs(np.sin(x) * np.cos(y)) * np.exp(0.5 * abs(1 - np.sqrt(abs(x) + abs(y))))


def decay():
    t = np.linspace(0, 10, 100)
    y = 500 * np.exp(-t / 2) + 40 + 30 * np.random.default_rng(114).normal(size=t.size)

    def model(P):
        return P[:, 0:1] * np.exp(-t / P[:, 1:2]) + P[:, 2:3]

    def loss(P):
        return np.sum(((y - model(P)) / 30) ** 2, axis=1)

    return t, y, model, loss


def main():
    z, B, _ = search19("ga", banana, [-3] * 2, [3] * 2, 5050, 1)
    fit = minimize(banana, z, method="Nelder-Mead", options={"xatol": 1e-10})
    assert max(abs(fit.x)) <= 3
    print("GA and local fit", z, B[-1], fit.x, fit.fun)
    for j, (limit, f) in enumerate([(np.pi / 2, fa), (10, fb)], 1):
        hi = np.full(2, limit)
        z, B, _ = search19("ga", f, -hi, hi, 5050, 1)
        show = np.sin if j == 1 else np.asarray
        print("GA", show(z), B[-1])
        starts = np.random.default_rng(114).uniform(-limit, limit, (40, 2))
        solutions = [local19(f, x, limit, j) for x in starts]
        good = [(p, c) for p, c, ok in solutions if ok]
        p, c = min(good, key=lambda item: item[1])
        q, d, _ = poll19(f, p, -hi, hi, limit / 100, 1e-8)
        print("Local and poll", show(p), c, len(good), show(q), d)
    t, y, model, loss = decay()
    lo, hi = [0, 0.2, -100], [1000, 10, 200]
    z, B, _ = search19("ga", loss, lo, hi, 5050, 1)

    def profile(b):
        X = np.c_[np.exp(-t / b), np.ones_like(t)]
        a, c = np.linalg.lstsq(X, y, rcond=None)[0]
        return np.array([[a, b, c]])

    best = minimize_scalar(
        lambda b: loss(profile(b))[0],
        method="bounded",
        bounds=(0.2, 10),
        options={"xatol": 1e-10},
    )
    P = profile(best.x)
    assert ((P >= lo) & (P <= hi)).all()
    print("Decay", z, B[-1], P, loss(P))
    plt.plot(t, y, "o", t, model(z[None, :])[0], "--", t, model(P)[0], "-")
    plt.legend(["Data", "GA", "Profile"])
    plt.xlabel("Time")
    plt.ylabel("Signal")
    plt.show()


if __name__ == "__main__":
    main()
