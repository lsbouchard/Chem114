"""Check repeated-sampling coverage with fixed and freshly drawn sources."""

import numpy as np


def main():
    rng = np.random.default_rng(114)
    labs, n, s, z = 10_000, 5, 0.20, 1.96
    m0, d0 = 5.20, 0.10
    v = 1 / (1/d0**2 + n/s**2)
    print("Mean CI, credible, prediction, posterior prediction, CI used for prediction")
    for protocol in ("Fixed", "Prior draws"):
        mu = np.full(labs, 5.0) if protocol == "Fixed" else rng.normal(m0, d0, labs)
        # Each column is an independent laboratory.
        xb = mu + rng.normal(0, s, (n, labs)).mean(axis=0)
        future = mu + rng.normal(0, s, labs)
        m = v * (m0/d0**2 + n*xb/s**2)
        hit = np.array([
            abs(xb - mu) <= z * s / np.sqrt(n),
            abs(m - mu) <= z * np.sqrt(v),
            abs(xb - future) <= z * s * np.sqrt(1 + 1/n),
            abs(m - future) <= z * np.sqrt(s**2 + v),
            abs(xb - future) <= z * s / np.sqrt(n),
        ])
        print(protocol, hit.mean(axis=1))


if __name__ == "__main__":
    main()
