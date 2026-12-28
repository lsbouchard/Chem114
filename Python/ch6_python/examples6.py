"""Monte Carlo propagation for a magnitude and a diffusion coefficient."""

import numpy as np


def main():
    size = 100_000
    x, y = np.random.default_rng(114).standard_normal((2, size))
    r = np.hypot(x, y)
    r6 = np.hypot(6 + x, y)
    limits = np.quantile(r, [0.025, 0.975], method="inverted_cdf")
    print("Mean and sample SD at offsets 0 and 6")
    print(r.mean(), r.std(ddof=1), r6.mean(), r6.std(ddof=1))
    print("Central 95% range at zero", limits)
    print("Monte Carlo SE of mean", r.std(ddof=1) / np.sqrt(size))
    assert abs(r.std(ddof=1) - np.sqrt((4 - np.pi) / 2)) < 0.01
    assert abs(r.mean() - np.sqrt(np.pi / 2)) < 0.01
    counts_a, _ = np.histogram(r, np.linspace(0, 4.8, 49))
    counts_b, _ = np.histogram(r6, np.linspace(2, 10, 57))
    print("Counts in plotted ranges", counts_a.sum(), counts_b.sum())

    # Calibrate Gaussian correlation h to obtain lognormal correlation rho.
    s1, s2 = np.sqrt(np.log1p(np.array([0.01, 0.03])**2))
    print("Correlation, mean diffusivity, SD (m^2/s), coefficient of variation")
    for rho in (0.60, -0.60):
        h = np.log1p(rho * 0.01 * 0.03) / (s1 * s2)
        w = h * x + np.sqrt(1 - h**2) * y
        length = 10e-6 * np.exp(s1 * x - s1**2 / 2)
        time = 2.5e-3 * np.exp(s2 * w - s2**2 / 2)
        d = length**2 / (4 * np.pi**2 * time)
        print(rho, d.mean(), d.std(ddof=1), d.std(ddof=1) / d.mean())


if __name__ == "__main__":
    main()
