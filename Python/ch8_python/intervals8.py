"""Four intervals for five independent voltage measurements."""

import numpy as np
import matplotlib.pyplot as plt
from scipy.special import erf


def main():
    x = np.array([4.8, 5.0, 5.2, 5.1, 4.9])
    s, n, xb, z = 0.20, len(x), x.mean(), 1.96
    m0, d0 = 5.20, 0.10
    v = 1 / (1/d0**2 + n/s**2)
    m = v * (m0/d0**2 + n*xb/s**2)
    center = np.array([xb, m, xb, m])
    sd = np.sqrt([s**2/n, v, s**2 * (1 + 1/n), s**2 + v])
    limits = np.column_stack((center - z*sd, center + z*sd))
    print("Mean CI, mean CrI, prediction, posterior prediction (mV)")
    print(limits)

    # Vary only the prior.
    mu0 = np.array([5.20, 5.20, 5.50])
    d = np.array([1.00, 0.10, 0.05])
    variance = 1 / (1/d**2 + n/s**2)
    mean = variance * (mu0/d**2 + n*xb/s**2)
    width = z * np.sqrt(variance)
    print("Posterior mean and 95% limits, one prior per row")
    print(np.column_stack((mean, mean - width, mean + width)))

    # Deliberately use the mean CI for a single future reading.
    size = np.arange(1, 401)
    half = z * s / np.sqrt(size)
    pred = z * s * np.sqrt(1 + 1/size)
    wrong = erf(z / np.sqrt(2 * (size + 1)))
    print("Mean CI coverage for a new reading at n = 5", wrong[n-1])
    _, (a, b) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    a.semilogx(size, half, color="teal", lw=2, label="Mean")
    a.semilogx(size, pred, color="#664291", lw=2, label="Next reading")
    a.set(title="(a) Same data, different targets", ylabel="95% half-width (mV)", ylim=(0, 0.6))
    b.semilogx(size, 100 * wrong, color="#b04020", lw=2, label="Mean CI")
    b.axhline(95, color="#664291", lw=2, label="Prediction interval")
    b.plot(n, 100 * wrong[n-1], "o", color="#b04020")
    b.text(7, 60, f"{wrong[n-1]:.1%}", color="#b04020")
    b.set(title="(b) Which interval predicts?", ylabel="Coverage of next reading (%)", ylim=(0, 100))
    for ax in (a, b):
        ax.set(xlim=(1, 400), xlabel="Independent readings")
        ax.set_xticks([1, 5, 25, 100, 400], ["1", "5", "25", "100", "400"])
        ax.grid(alpha=0.3)
        ax.legend(loc="center right")
    plt.show()


if __name__ == "__main__":
    main()
