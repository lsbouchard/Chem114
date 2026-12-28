"""Magnetic moment in Bohr magnetons and spin-only electron count."""

import numpy as np


def s4moment(chiPara, T):
    if min(chiPara, T) <= 0:
        raise ValueError("Expected positive susceptibility and temperature")
    mu = (
        np.sqrt(3 * 1.380649e-23 * T * chiPara / (4 * np.pi * 1e-7 * 6.02214076e23))
        / 9.2740101e-24
    )
    return mu, np.sqrt(1 + mu**2) - 1
