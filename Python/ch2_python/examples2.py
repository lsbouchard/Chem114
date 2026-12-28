"""Strict and inclusive pipette delivery limits."""

import numpy as np


def main():
    v = np.array([9.98, 10.00, 9.96, 9.98, 9.94, 10.00, 9.98, 10.02, 9.96])
    print("Below, at or below, exactly at 9.98 mL")
    print(np.mean(v < 9.98), np.mean(v <= 9.98), np.mean(v == 9.98))
    print("Mean, empirical variance, sample variance, sample SD")
    print(v.mean(), v.var(), v.var(ddof=1), v.std(ddof=1))
    assert (v < 9.98).sum() == 3 and (v <= 9.98).sum() == 6
    assert abs(np.sum((v - v.mean())**2) - 0.0048) < 1e-12


if __name__ == "__main__":
    main()
