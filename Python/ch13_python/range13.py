"""Simulate Tukey and Dunnett reference distributions."""

import numpy as np


def main():
    labs, g, df = 200_000, 3, 6
    rng = np.random.default_rng(114)
    z = rng.standard_normal((labs, g))
    scale = np.sqrt(rng.chisquare(df, labs) / df)
    q = np.ptp(z, axis=1) / scale
    m = np.max(abs(z[:, 1:] - z[:, :1]), axis=1) / (np.sqrt(2) * scale)
    print("Tukey and Dunnett 95th percentiles")
    print(np.quantile([q, m], 0.95, axis=1, method="inverted_cdf"))
    print("Reference tail areas", np.mean(q > 4.3392), np.mean(m > 2.86275))
    print("Example tails", np.mean(q > 3 * np.sqrt(3)), np.mean(m > 4 * np.sqrt(1.5)))


if __name__ == "__main__":
    main()
