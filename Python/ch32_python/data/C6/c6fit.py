"""Parabolic oxidation of copper. Fit initial film age and signed mass gain."""

import numpy as np
from types import SimpleNamespace as Result
from scipy.optimize import minimize_scalar
from .c6area import c6area


def c6fit(t, m, window, dims, rho):
    A, B = c6area(dims, rho)
    keep = (t >= window[0]) & (t <= window[1])
    t, m = t[keep], m[keep]
    if len(t) < 12 or np.any(np.diff(t) <= 0):
        raise ValueError("Check fit window")
    span = t[-1] - t[0]
    v = (t - t[0]) / span
    naive = np.polyfit(v, m**2, 1)[0] / span * B**2 / 2
    f = Result(t=t, m=m, naive=naive, area=A, B=B, k=np.nan, ok=False, note="")
    if m[-4:].mean() <= m[:4].mean():
        return f

    def trial(w):
        q = np.exp(w)
        z = np.r_[0, v[1:] / (np.sqrt(v[1:] + q) + np.sqrt(q))]
        p, c = np.polyfit(z, m, 1)
        return p, c, p * z + c

    def loss(w):
        return np.sum((trial(w)[2] - m) ** 2)

    grid = np.arange(-16, 12.1, 0.5)
    j = np.argmin([loss(v) for v in grid])
    if j == len(grid) - 1:
        return f
    w = minimize_scalar(
        loss,
        bounds=grid[[max(0, j - 1), j + 1]],
        method="bounded",
        options={"xatol": 1e-10},
    ).x
    if loss(-np.inf) <= loss(w):
        w = -np.inf
    p, c, pred = trial(w)
    noise = np.sqrt(loss(w) / len(m))
    line = np.polyval(np.polyfit(v, m, 1), v)
    if (
        p <= 0
        or np.ptp(pred) < 5 * noise
        or np.linalg.norm(line - pred) < max(3 * noise, 1e-9 * np.linalg.norm(m))
    ):
        return f
    f.p, f.c, f.theta = p / np.sqrt(span), c, span * np.exp(w)
    f.k, f.pred, f.res, f.ok = (B * f.p) ** 2 / 2, pred, m - pred, True
    if f.theta > 5 * span:
        f.note = "Weak curvature"
    if abs(f.res).max() > 5 * noise:
        f.note += " Check isolated residuals"
    return f
