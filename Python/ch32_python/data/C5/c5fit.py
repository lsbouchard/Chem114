"""Fit conductivity decay, profiling the linear endpoints at each trial rate."""

from types import SimpleNamespace as Result
import numpy as np
from scipy.optimize import minimize_scalar
from .c5q import c5q


def c5fit(t, y, a, b, window, fixed=None):
    keep = (t >= window[0]) & (t <= window[1])
    u, z = t[keep], y[keep]
    if len(z) < 10 or not np.all(z > 0) or np.any(np.diff(t) <= 0):
        raise ValueError("Check time axis and window")
    pre = np.median(y[t < 0]) if np.any(t < 0) else np.nan
    f = Result(ok=False, k=np.nan, t=u, y=z, pre=pre, notes=[])
    if np.median(z[:4]) <= np.median(z[-4:]):
        return f

    def trial(ell):
        q = c5q(u, a, b, np.exp(ell))
        X = np.column_stack((q, 1 - q))
        ep = np.linalg.lstsq(X, z, rcond=None)[0] if fixed is None else np.array(fixed)
        return ep, X @ ep

    def loss(v):
        return np.sum((z - trial(v)[1]) ** 2)

    grid = np.linspace(np.log(1e-4), np.log(10), 81)
    j = np.argmin([loss(v) for v in grid])
    if j in (0, len(grid) - 1):
        return f
    ell = minimize_scalar(
        loss, bounds=grid[[j - 1, j + 1]], method="bounded", options={"xatol": 1e-10}
    ).x
    (f.top, f.bottom), f.pred = trial(ell)
    f.res = z - f.pred
    f.rms = np.sqrt(np.mean(f.res**2))
    fall = f.pred[0] - f.pred[-1]
    if not f.top > f.bottom > 0 or fall <= 5 * f.rms:
        return f
    f.k, f.ok = np.exp(ell), True
    if not np.isfinite(pre) or abs(f.top / pre - 1) > 0.05:
        f.notes.append("Check initial extrapolation")
    if fall < 0.4 * (f.top - f.bottom):
        f.notes.append("Test endpoint sensitivity")
    return f
