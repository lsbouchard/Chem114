"""Propagate paired fit errors and common calibration and stock errors."""

import numpy as np
from types import SimpleNamespace as Result
from .c4series import c4series


def c4uncert(P, fits, cal, stocks, Ka, Kd, sd, N, seed=114):
    rng = np.random.default_rng(seed)
    if len(sd) != 5 or min(sd) < 0 or N < 100:
        raise ValueError("Check standard deviations and draw count")
    e, t = np.zeros((2, len(fits), N))
    for i, f in enumerate(fits):
        cov = f.cov[np.ix_([0, 2], [0, 2])]
        e[i], t[i] = rng.multivariate_normal([f.Einf, f.tau], cov, N).T
        t[i] *= 1 + sd[4] * rng.normal(size=N)
    bd = cal + rng.normal(size=(N, 2)) * sd[:2]
    b = 1 + sd[2] * rng.normal(size=N)
    a = 1 + sd[3] * rng.normal(size=N)
    st = stocks * np.column_stack((a * b, b))
    if np.any(t <= 0) or np.any(st <= 0):
        raise ValueError("Nonphysical draws")
    r = c4series(P, e, t, bd, st, Ka, Kd)
    draws = np.column_stack((r.kf, r.kb, r.Kd))
    pct = (
        np.percentile(draws[r.valid], [2.5, 50, 97.5], axis=0)
        if r.valid.sum() > 1
        else np.full((3, 3), np.nan)
    )
    return Result(draws=draws, pct=pct, invalid=(~r.valid).mean())
