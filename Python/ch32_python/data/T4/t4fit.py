"""Estimate the dipole moment from dielectric and density increments."""

import numpy as np
from types import SimpleNamespace as Result


def t4fit(z, s):
    A = s.dry[1] - s.dry[0]
    x = (z[:, 1] / s.M2) / (z[:, 0] / s.M1 + z[:, 1] / s.M2)
    eps = (z[:, 2] - s.blank) / A
    rho = z[:, 3:6].mean(axis=1) / s.V
    mass = (1 - x) * s.M1 + x * s.M2
    additive = mass / ((1 - x) * s.M1 / s.rho1 + x * s.M2 / s.rho2)

    def line(y):
        m, c = np.polyfit(x, y, 1)
        e = y - m * x - c
        return m, c, e, np.sqrt((e @ e) / (len(y) - 2) / np.sum((x - x.mean()) ** 2))

    f = Result(
        x=x,
        eps=eps,
        rho=rho,
        rhoSD=z[:, 3:6].std(axis=1, ddof=1) / s.V,
        A=A,
        solventRatio=np.diff(s.solvent)[0] / A,
        rhoAdd=additive,
        VE=mass * (1 / rho - 1 / additive),
    )
    f.a, f.e0, f.eRes, f.aSE = line(eps)
    f.b, f.r0, f.rRes, f.bSE = line(rho)
    f.bRange = line(additive)[0]
    f.bAdd = s.rho1 * s.M2 / s.M1 * (1 - s.rho1 / s.rho2)

    def F(u):
        return (u - 1) / (u + 2)

    f.Pdis = F(s.nD**2) * s.M2 / s.rho2
    f.P = 3 * s.M1 * f.a / (s.rho1 * (s.e1 + 2) ** 2) + F(s.e1) * (
        s.M2 / s.rho1 - s.M1 * np.array([f.b, f.bAdd]) / s.rho1**2
    )
    f.Por = f.P - f.Pdis
    if min(f.Por) <= 0:
        raise ValueError("Nonpositive orientation term")
    f.fraction = f.Por / f.P
    f.muCm = np.sqrt(
        9 * 8.8541878128e-12 * 1.380649e-23 * s.T * f.Por * 1e-6 / 6.02214076e23
    )
    f.muD = f.muCm / 3.33564e-30
    return f
