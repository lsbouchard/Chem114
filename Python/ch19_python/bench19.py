"""Compare search strategies over multiple seeds and equal budgets."""

import matplotlib.pyplot as plt
import numpy as np
from search19 import search19

solvers = ("pso", "sa", "ga")


def rastrigin(X):
    return np.sum(X**2 + 20 * np.sin(np.pi * X) ** 2, axis=1)


def ackley(X):
    radius = np.sqrt(np.mean(X**2, axis=1))
    phase = np.cos(2 * np.pi * X).mean(axis=1)
    return -20 * np.expm1(-0.2 * radius) - np.e * np.expm1(phase - 1)


def banana(X):
    x, y = X.T
    return (1 - x) ** 2 + 100 * (y - x * x) ** 2


def main():
    _, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    for ax, f in zip(axes[0], (ackley, rastrigin)):
        records = np.empty((5050, 20, 3))
        for i, method in enumerate(solvers):
            for j in range(20):
                z, B, H = search19(method, f, [-5] * 2, [5] * 2, 5050, j + 1)
                records[:, j, i] = B
                if j == 0 and f is rastrigin:
                    print(method, z, B[-1])
                    if method == "sa":
                        axes[1, 1].plot(np.arange(1, 151), np.c_[H[:150, -1], B[:150]])
            last = np.sort(records[-1, :, i])
            print(
                f.__name__,
                method,
                last[[4, 9, 10, 15]],
                np.median(last),
                sum(last <= 0.01),
            )
        assert (np.diff(records, axis=0) <= 0).all()
        ax.semilogy(np.arange(1, 5051), np.maximum(np.median(records, axis=1), 1e-15))
        ax.set(title=f.__name__, xlabel="Evaluations", ylabel="Median record")
        ax.legend(solvers)
    axes[1, 1].legend(["Current", "Record"])
    axes[1, 1].set_xlabel("Evaluations")
    z, B, H = search19("sa", rastrigin, [-5] * 2, [5] * 2, 1001, 1, (100, 0.95, -0.1))
    print("1000 proposals", z, B[-1], H[-1, -1])
    tune = [
        [
            (50, 0.7, 1.5, 1.5),
            (50, 0.9, 1.5, 1.5),
            (50, 0.7, 2, 1.5),
            (50, 0.7, 1.5, 2),
        ],
        [(100, 0.95, -0.1), (50, 0.95, -0.1), (100, 0.99, -0.1), (100, 0.95, -0.2)],
        [(50, 0.8, 0.01), (100, 0.8, 0.01), (50, 0.9, 0.01), (50, 0.8, 0.05)],
    ]
    _, panels = plt.subplots(1, 3, figsize=(11, 4), layout="constrained")
    for ax, method, settings in zip(panels, solvers, tune):
        for cfg in settings:
            curves = [
                search19(method, banana, [-2] * 2, [2] * 2, 3000, j, cfg)[1]
                for j in range(1, 11)
            ]
            med = np.median(curves, axis=0)
            print(method, cfg, med[-1])
            ax.semilogy(np.arange(1, 3001), np.maximum(med, 1e-15))
        ax.set(title=method, xlabel="Evaluations")
        ax.legend(["1", "2", "3", "4"])

    x = np.arange(1, 6)
    y = np.array([2.1, 4.9, 9, 16.2, 25.3])
    X = np.vander(x, 3)
    ref = np.linalg.lstsq(X, y, rcond=None)[0]

    def rss(P):
        return ((P @ X.T - y) ** 2).sum(axis=1)

    xx = np.linspace(1, 5, 100)
    ax = axes[1, 0]
    ax.plot(x, y, "ko")
    baseline = rss(ref[None, :])[0]
    print("Quadratic", ref, baseline)
    for method in solvers:
        z, B, _ = search19(method, rss, [-10] * 3, [10] * 3, 5050, 1)
        assert B[-1] >= baseline - 1e-12
        print(method, z, B[-1])
        ax.plot(xx, np.polyval(z, xx))
    ax.plot(xx, np.polyval(ref, xx), "k--")
    ax.legend(["Data", *solvers, "Least squares"])
    z, B, _ = search19("ga", banana, [-3] * 2, [3] * 2, 5050, 1)
    print("Banana", z, B[-1])
    plt.show()


if __name__ == "__main__":
    main()
