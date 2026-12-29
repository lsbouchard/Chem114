"""Load and reduce the packaged teaching data. All paths are relative to this file."""

from pathlib import Path
from types import SimpleNamespace as Result
import numpy as np
from scipy.optimize import minimize

from data.C4.c4fit import c4fit
from data.C4.c4series import c4series
from data.C5.c5fit import c5fit
from data.C6.c6fit import c6fit
from data.CV.cvread import cvread
from data.CV.cvpeaks import cvpeaks
from data.CV.cvstep import cvstep
from data.S2.s2pick import s2pick
from data.S2.s2fit import s2fit
from data.S3.s3fit import s3fit
from data.S4.s4runs import s4runs
from data.S4.s4moment import s4moment
from data.S6.s6reduce import s6reduce
from data.S8.s8fit import s8fit
from data.S8.s8line import s8line
from data.T4.t4example import t4example
from data.T4.t4fit import t4fit


def station114(code):
    root = Path(__file__).parent / "data" / code

    def read(name, skip=0):
        return np.loadtxt(root / (name + ".csv"), delimiter=",", skiprows=skip)

    d = Result()
    if code == "C4":
        P = read("demo_runs")
        t, *signals = read("demo_traces").T
        d.P, d.t, d.y = P, t, signals[0]
        fits = [c4fit(t, y, row[4:6], row[3], 0.046) for row, y in zip(P, signals)]
        assert all(f.ok for f in fits)
        d.f, d.fits = fits[0], fits
        d.tau = np.array([f.tau for f in fits])
        E = np.array([f.Einf for f in fits])
        d.window = np.array(
            [c4fit(t, d.y, [a, 60], P[0, 3], 0.046).tau for a in range(2, 7)]
        )
        runs = [
            c4series(P, E, d.tau, [174, -3], [0.020, 0.400], 7.4e-7, K)
            for K in (40, 50, 60)
        ]
        d.r = runs[1]
        d.sensitivity = np.array([r.Kd for r in runs])
        d.blank = signals[-1]
        assert not c4fit(t, d.blank, [3, 60], 0, 0.046).ok

        # At fixed concentrations, refit one pair of rate constants to all eight traces.
        def loss(w):
            kf, kb = np.exp(w)
            total = 0
            for f, x in zip(fits, d.r.x):
                H = np.column_stack(
                    (np.ones_like(f.t), np.exp(-(4 * kf * x + kb) * (f.t - f.t[0])))
                )
                e = f.E - H @ np.linalg.lstsq(H, f.E, rcond=None)[0]
                total += e @ e
            return total

        fit = minimize(loss, np.log([d.r.kf, d.r.kb]), method="Nelder-Mead", tol=1e-9)
        d.joint, d.rss = np.exp(fit.x), fit.fun
    elif code == "C5":
        P = read("demo_runs", 1)
        t, *signals = read("demo_traces", 1).T
        fits = [c5fit(t, y, row[2], row[3], row[4:6]) for row, y in zip(P, signals)]
        assert all(f.ok for f in fits)
        d.P, d.f = P, fits[0]
        d.k = np.array([f.k for f in fits])
        d.v = d.k * P[:, 2] * P[:, 3]
        d.T = P[[3, 0, 4], 1] + 273.15
        d.rate = d.k[[3, 0, 4]]
    elif code == "C6":
        P = read("demo_runs", 1)
        M = read("demo_mass", 1)
        fits = [
            c6fit(M[:, 0], M[:, 2 * j + 1] - M[:, 2 * j + 2], r[6:8], r[3:6], 6)
            for j, r in enumerate(P)
        ]
        assert all(f.ok for f in fits)
        d.f = fits[2]
        d.k = np.array([f.k for f in fits])
        d.naive = np.array([f.naive for f in fits])
        d.T = P[:, 2] + 273.15
    elif code == "CV":
        E, I = cvread(root / "0.004M_KNO3_10mV_sec.txt")
        d.p = cvpeaks(E, I, 1, [0.21, 0.46], [0.52, 0.63], [0.055, 0.15])
        d.E, d.I = E, I * 1e6
        d.rate, d.step = read("rate", 1), read("step", 1)
        d.g = cvstep(*d.step.T, [2, 20], 0.068, 4, "step")
    elif code == "S2":
        h = read("HCl")
        rows = [1412, 1509, 1602, 1694, 1783, 1954, 2035, 2114, 2190, 2264]
        nu, grid = s2pick(h, rows)
        d = s2fit(np.r_[-5:0, 1:6], nu, "HX", False)
        d.grid, d.h, d.rows, d.dcl = grid, h, rows, read("DCl")
    elif code == "S3":
        d.P = read("demo_X")
        z = s3fit(d.P, 1)
        d.s, d.fit, d.spectra = z.s, z.estimates, read("demo_X_spectra")
    elif code == "S4":
        P, A = read("demo_prep"), read("demo_readings")
        d = s4runs(P, A, False)
        d.A, d.P = A, P
        d.mu, d.spin = s4moment(d.meanM[0], P[1, 6])
    elif code == "S6":
        S = read("demo_DMB")
        d = s6reduce(S, read("demo_DMB_prep"), [425, 525], 430, 11.6)
        d.spectra = S
        d.other = s6reduce(
            read("demo_Nap"), read("demo_Nap_prep"), [425, 525], 430, 11.6
        )
    elif code == "S7":
        d.R, d.rel, d.rho = 1.020, .005, .8
        d.y, d.h = np.array([-9., -5., -3.]), .5
        d.tau, d.u, d.corr = np.array([.5, 1.]), np.array([.02, .04]), .5
    elif code == "S8":
        d = s8fit(root / "demo_T.csv", [2866, 2874], False)
        d.B = s8fit(root / "demo_B.csv", [2852, 2863, 2877, 2888], False)
        d.series = read("demo_series")
        d.line = s8line(*d.series[:, :2].T)
    elif code == "T4":
        fits = [t4fit(*t4example(name)) for name in ("CB", "ortho", "meta")]
        d.f = fits[0]
        d.mu = np.array([f.muD for f in fits])
    elif code == "T9":
        A = read("Helium", 1)[:-1]  # Exclude the trailing zero marker.
        d.t, d.x, d.y = A.T
        assert np.all(np.diff(d.t) > 0)
        d.zero = np.array(
            [d.y[(d.t >= a) & (d.t <= b)].mean() for a, b in [(135, 200), (1980, 2050)]]
        )
        d.co2, d.w = read("CarbonDioxide", 1), read("windows", 1)
        t = d.co2[:, 0]
        d.points = np.array(
            [d.co2[(t >= a) & (t <= b), 1:3].mean(axis=0) for a, b in d.w]
        )
    elif code == "T10":
        rng = np.random.default_rng(114)
        d.dt, d.D, d.s = 0.02, 0.2, 0.06
        steps = np.sqrt(2 * d.D * d.dt) * rng.normal(size=(160, 600))
        d.X = np.vstack([np.zeros(600), steps.cumsum(axis=0)])
        d.Y = d.X + d.s * rng.normal(size=d.X.shape)
        d.v = np.diff(d.Y, axis=0)
        d.msd = np.array(
            [((d.Y[j:] - d.Y[:-j]) ** 2).mean(axis=0) for j in range(1, 13)]
        )
    else:
        raise ValueError("Unknown station code")
    return d
