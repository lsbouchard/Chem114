"""Least-squares straight line with estimated slope standard error."""

from types import SimpleNamespace as Result
import numpy as np


def cvline(x, y):
    slope, intercept = np.polyfit(x, y, 1)
    e = y - slope * x - intercept
    se = np.linalg.norm(e) / np.sqrt((len(x) - 2) * np.sum((x - x.mean()) ** 2))
    return Result(slope=slope, intercept=intercept, residual=e, slopeSE=se)
