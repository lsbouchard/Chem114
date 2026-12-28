"""Reduce repeated balance readings by run and current."""

import numpy as np
from .s4reduce import s4reduce


def s4runs(P, A, show=True, chiAir=0):
    I = np.unique(A[:, 1])
    m, sd, span, count, drift = np.zeros((5, len(P) + 2, len(I)))
    for i, j in np.ndindex(m.shape):
        t, y = A[(A[:, 0] == i) & (A[:, 1] == I[j]), 2:4].T
        if len(y) < 2:
            raise ValueError("Missing replicate readings")
        m[i, j], sd[i, j], count[i, j] = y.mean(), y.std(ddof=1), len(y)
        span[i, j] = t[-1] - t[0]
        drift[i, j] = np.polyfit(t - t[0], y, 1)[0] * span[i, j]
    r = s4reduce(P, I, m, chiAir)
    r.mean_g, r.sd_mg, r.span_s, r.count, r.drift_mg = (
        m,
        1000 * sd,
        span,
        count,
        1000 * drift,
    )
    if show:
        import matplotlib.pyplot as plt

        print(np.column_stack((r.I, r.K, r.checkPercent)), r.chiV * 1e6, r.chiM * 1e9)
        fig, ax = plt.subplots(2, 1)
        ax[0].plot(r.I, r.K, "o-")
        ax[0].set_ylabel("Apparatus constant (N)")
        ax[1].plot(r.I, 1e6 * r.chiV.T, "o-")
        ax[1].set(xlabel="Current (A)", ylabel="Volume susceptibility × 10⁶")
        plt.show()
    return r
