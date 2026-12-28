"""Reciprocal, scaled and direct fits of the charge-transfer equilibrium."""

import numpy as np
from types import SimpleNamespace as Result
from scipy.optimize import minimize_scalar


def s3solve(D, I, s, L):
    if s.ndim == 2:
        results = [s3solve(D, I, v, L) for v in s.T]
        return Result(
            **{
                k: np.stack(
                    [getattr(r, k) for r in results],
                    axis=0 if k in ("values", "coef", "boundary") else 1,
                )
                for k in vars(results[0])
            }
        )
    mb = bb = ms = bs = kb = eb = ks = es = np.nan
    if np.all(s > 0):
        h = I * L / s
        mb, bb = np.polyfit(1 / D, h, 1)
        ms, bs = np.polyfit(D, D * h, 1)
        if min(mb, bb) > 0:
            kb, eb = bb / mb, 1 / bb
        if min(ms, bs) > 0:
            ks, es = ms / bs, 1 / ms

    def trial(v):
        b = D + I + 10.0 ** (-v)
        x = 2 * I * D / (b + np.sqrt(b * b - 4 * D * I))
        F = L * x
        amp = max(0, (F @ s) / (F @ F))
        return x, amp, F * amp

    v = minimize_scalar(
        lambda v: np.sum((trial(v)[2] - s) ** 2),
        bounds=(-4, 4),
        method="bounded",
        options={"xatol": 1e-11},
    ).x
    x, e, pred = trial(v)
    return Result(
        values=np.array([kb, ks, 10.0**v, eb, es, e]),
        coef=np.array([mb, bb, ms, bs]),
        x=x,
        pred=pred,
        boundary=abs(v) > 3.999 or e <= 0,
    )
