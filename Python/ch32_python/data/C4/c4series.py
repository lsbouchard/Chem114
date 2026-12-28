"""Convert fitted voltages to concentrations. Columns can represent Monte Carlo draws."""

import numpy as np
from types import SimpleNamespace as Result


def c4series(P, Einf, tau, cal, stocks, Ka, Kd):
    VA, Vn, VB = P[:, 1:4].T
    if np.ndim(Einf) == 2:
        VA, Vn, VB = [x[:, None] for x in (VA, Vn, VB)]
    E4, E7 = np.asarray(cal).T
    CA, CB = np.asarray(stocks).T
    if np.any(E4 == E7) or np.any(np.asarray(tau) <= 0) or min(Ka, Kd) <= 0:
        raise ValueError("Check calibration and physical parameters")
    pH = 7 + (Einf - E7) / ((E7 - E4) / 3)
    before = CA * VA / (VA + Vn)
    C = (CA * VA + CB * VB) / (VA + Vn + VB)
    a = 1 + Ka * 10**pH
    x = 2 * C / (a + np.sqrt(a * a + 8 * Kd * C))
    xc = x - x.mean(axis=0)
    rate = 1 / np.asarray(tau)
    slope = (xc * (rate - rate.mean(axis=0))).sum(axis=0) / (xc**2).sum(axis=0)
    kf = slope / 4
    kb = rate.mean(axis=0) - slope * x.mean(axis=0)
    valid = (kf > 0) & (kb > 0)
    return Result(
        pH=pH,
        before=before,
        C=C,
        percent=100 * (C / before - 1),
        x=x,
        y=(a - 1) * x,
        d=Kd * x * x,
        rate=rate,
        slope=slope,
        kf=kf,
        kb=kb,
        valid=valid,
        Kd=np.where(valid, kf / kb, np.nan),
        residual=rate - (kb + x * slope),
    )
