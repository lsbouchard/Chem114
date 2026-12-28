"""Remove the empty tube contribution and calibrate against the reference."""

from types import SimpleNamespace as Result
import numpy as np


def s4reduce(P, I, m, chiAir=0):
    water = -0.720 * 4 * np.pi * 1e-9
    rho = 1000 * P[:, 5] / P[:, 4]
    c = 1e6 * P[:, 0] / (P[:, 1] * P[:, 3])
    dry = c * P[:, 2] / 1000
    p = dry / rho
    ref = rho[0] * (10030 * p[0] / P[0, 6] - 0.720 * (1 - p[0])) * 4 * np.pi * 1e-9
    delta = m[:, 1:] - m[:, 0:1]
    d = delta[1:] - delta[0]
    K = 9.80665e-3 * d[0] / (ref - chiAir)
    chi = chiAir + (ref - chiAir) * d[1:-1] / d[0]
    molar = (chi - water * (rho[1:] - dry[1:])[:, None]) / c[1:, None]
    return Result(
        I=I[1:],
        rho=rho,
        p=p,
        cM=c / 1000,
        ref=ref,
        K=K,
        delta_mg=delta * 1000,
        d_mg=d * 1000,
        checkPercent=100 * (d[-1] / d[0] - 1),
        chiV=chi,
        chiM=molar,
        meanM=molar.mean(axis=1),
    )
