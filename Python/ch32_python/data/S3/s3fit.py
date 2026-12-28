"""Subtract both controls and examine the profile sum of squares."""

from types import SimpleNamespace as Result
import numpy as np
from .s3solve import s3solve


def s3fit(P, L):
    D, I = P[:, :2].T
    if L <= 0 or np.min(P[:, :2]) <= 0 or len(np.unique(D)) < 3:
        raise ValueError("Check concentrations and path length")
    s = P[:, 2] - P[:, 3] - P[:, 4]
    q = s3solve(D, I, s, L)
    ctrl = P[:, 3:5] / (L * P[:, :2])
    k = np.logspace(-4, 4, 321)
    B = (D + I)[:, None] + 1 / k
    prod = (D * I)[:, None]
    F = L * 2 * prod / (B + np.sqrt(B * B - 4 * prod))
    E = np.maximum(0, (s @ F) / (F**2).sum(axis=0))
    profile = np.column_stack((k, E, ((s[:, None] - F * E) ** 2).sum(axis=0)))
    return Result(
        D=D,
        I=I,
        s=s,
        estimates=q.values,
        boundary=q.boundary,
        K=q.values[2],
        delta=q.values[5],
        x=q.x,
        fitted=q.pred,
        residual=s - q.pred,
        controlEps=ctrl,
        epsComplex=q.values[5] + ctrl.sum(axis=1).mean(),
        coefficients=q.coef,
        fraction=q.x / I,
        profile=profile,
    )
