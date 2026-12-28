"""Estimate exponential and gamma parameters from five photon delays."""

import numpy as np
from scipy.optimize import brentq
from scipy.special import digamma


def main():
    t = np.array([0.2, 0.5, 1.1, 2, 6.2])
    tau = t.mean()
    tau2 = np.sqrt(np.mean(t**2) / 2)
    print("Lifetime (ns), rate (1/ns), lifetime from second moment (ns)")
    print(tau, 1 / tau, tau2)
    assert abs(tau - 2) < 1e-12 and abs(tau2**2 - 4.394) < 1e-12

    # Problem 106. Eliminate the rate before solving for the shape.
    c = np.mean(np.log(tau / t))
    shape = brentq(lambda a: np.log(a) - digamma(a) - c, 0.01, 100)
    print("Gamma shape and rate", shape, shape / tau)


if __name__ == "__main__":
    main()
