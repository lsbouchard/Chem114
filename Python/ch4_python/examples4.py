"""How pairing two detector channels changes the uncertainty of a difference."""

import numpy as np


def main():
    x = np.array([10, 12, 14, 16])
    y = np.array([12, 14, 16, 18])
    print("Pairing, mean difference, sample SD of differences, covariance")
    for label, values in [("Matched", y), ("Reversed", y[::-1])]:
        delta = values - x
        cov = np.cov(x, values)
        variance = cov[0, 0] + cov[1, 1] - 2 * cov[0, 1]
        print(label, delta.mean(), delta.std(ddof=1), cov[0, 1])
        assert abs(variance - delta.var(ddof=1)) < 1e-12


if __name__ == "__main__":
    main()
