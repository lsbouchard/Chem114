"""Pointwise intervals for fluorescence standards and a fresh vial."""

import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t


def main():
    x = np.repeat(np.arange(4), 2)
    y = np.array([0.11, 0.09, 1.12, 1.08, 2.08, 2.12, 3.05, 3.09])
    n = len(x)
    design = np.column_stack((np.ones(n), x))
    b = np.linalg.lstsq(design, y, rcond=None)[0]
    residual = y - design @ b
    se = np.linalg.norm(residual) / np.sqrt(n - 2)
    critical = t.ppf(0.975, n - 2)
    c = np.linspace(0, 3, 301)
    fit = b[0] + b[1] * c
    h = 1/n + (c - x.mean())**2 / np.sum((x - x.mean())**2)
    hc = critical * se * np.sqrt(h)
    hp = critical * se * np.sqrt(1 + h)
    k = np.flatnonzero(c == 2)[0]
    print("Fit, mean half-width, new-reading half-width (mV)")
    print(fit[k], hc[k], hp[k])

    _, (a, b) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    a.plot(c, fit, color="#13314b")
    a.scatter(x, y, color="teal", edgecolor="black")
    a.scatter(2, 2.130, marker="D", color="#ffb82e", edgecolor="black")
    a.set(title="(a) Calibration", ylabel="Signal (mV)", ylim=(-0.2, 3.4))
    b.fill_between(c, -hp, hp, color="#e0d6f5", label="One new vial")
    b.fill_between(c, -hc, hc, color="#7dd1c4", label="Mean")
    b.axhline(0, color="black")
    b.scatter(x, residual, color="white", edgecolor="black")
    b.scatter(2, 2.130 - fit[k], marker="D", color="#ffb82e", edgecolor="black")
    b.text(0.7, 0.041, "New vial +0.042", color="#a63812")
    b.set(title="(b) Pointwise 95% limits", ylabel="Signal minus fit (mV)", ylim=(-0.105, 0.105))
    b.legend(loc="lower left")
    for ax in (a, b):
        ax.set(xlim=(-0.1, 3.1), xlabel="Concentration (micromolar)")
        ax.grid(alpha=0.3)
    plt.show()


if __name__ == "__main__":
    main()
