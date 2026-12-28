"""Simulated detector decay in seconds and millivolts."""
import numpy as np


def decay28():
    t = np.linspace(0, 10, 100)
    s = np.full_like(t, 30.)
    y = 500*np.exp(-t/2)+40+s*np.random.default_rng(114).normal(size=t.size)
    return t, y, s
