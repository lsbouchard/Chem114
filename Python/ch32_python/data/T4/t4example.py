"""Read one solute series and return its calibration constants."""

import numpy as np
from pathlib import Path
from types import SimpleNamespace as Result


def t4example(name):
    M2, rho2, nD = {
        "CB": (112.56, 1.1058, 1.524),
        "ortho": (147, 1.3059, 1.551),
        "meta": (147, 1.2884, 1.546),
    }[name]
    z = np.loadtxt(Path(__file__).with_name(name + ".csv"), delimiter=",", skiprows=1)
    return z, Result(
        T=293.15,
        M1=84.16,
        rho1=0.7785,
        e1=2.023,
        dry=[102, 166],
        solvent=[104, 233],
        blank=104,
        V=2,
        M2=M2,
        rho2=rho2,
        nD=nD,
    )
