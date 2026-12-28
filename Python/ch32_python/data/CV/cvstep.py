"""Estimate diffusion from the inverse-square-root time plot."""

import numpy as np
from .cvline import cvline


def cvstep(t, i, window, A, c_mM, mode):
    if mode != "step" or min(A, c_mM, window[0]) <= 0:
        raise ValueError("Use a positive time window after the step")
    keep = (t >= window[0]) & (t <= window[1])
    g = cvline(1 / np.sqrt(t[keep]), i[keep])
    g.time_s = t[keep]
    g.D = np.pi * (g.slope / (96485.33 * A * c_mM)) ** 2
    return g
