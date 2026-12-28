"""Compare Stern–Volmer fits for integrated emission and a single channel."""

from types import SimpleNamespace as Result
import numpy as np
from scipy.integrate import trapezoid


def s6reduce(S, P, window, peak, tau_ns):
    q, c = P[:, :2].T
    n = len(q)
    use = (S[:, 0] >= window[0]) & (S[:, 0] <= window[1])
    x, F = S[use, 0], S[use, 1:]
    ip = np.argmin(abs(x - peak))

    def fit(intensity):
        scans = intensity.reshape(n, -1) * (c[0] / c)[:, None]
        I = scans.mean(axis=1)
        sem = scans.std(axis=1, ddof=1) / np.sqrt(scans.shape[1])
        ratio = I[0] / I[1:]
        slope, intercept = np.polyfit(q[1:], ratio, 1)
        return Result(
            scans=scans,
            I=I,
            sem=sem,
            ratio=ratio,
            slope=slope,
            intercept=intercept,
            residual=ratio - intercept - slope * q[1:],
            kq=slope / (tau_ns * 1e-9),
        )

    return Result(
        q=q,
        bounds=[x[0], x[-1]],
        channel=x[ip],
        area=fit(trapezoid(F, x, axis=0)),
        peak=fit(F[ip]),
    )
