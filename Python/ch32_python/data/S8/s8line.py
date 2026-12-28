"""Fit the response around the mean temperature."""

import numpy as np
from types import SimpleNamespace as Result


def s8line(x, y):
    u = x - x.mean()
    slope, intercept = np.polyfit(u, y, 1)
    e = y - slope * u - intercept
    return Result(
        x0=x.mean(),
        slope=slope,
        intercept=intercept,
        residual=e,
        se=np.sqrt((e @ e) / (len(x) - 2) / (u @ u)),
    )
