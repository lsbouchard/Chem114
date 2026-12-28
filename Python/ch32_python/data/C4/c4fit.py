"""Profile a relaxation time, solving for plateau and amplitude at each trial."""

import numpy as np
from scipy.optimize import minimize_scalar
from types import SimpleNamespace as Result


def c4fit(t, E, window, dose, noise):
    if not (
        np.all(np.diff(t) > 0)
        and dose >= 0
        and noise > 0
        and 0 <= window[0] < window[1] <= t[-1]
    ):
        raise ValueError("Check time, dose, noise and bounds")
    keep = (t >= window[0]) & (t <= window[1])
    t, E = t[keep], E[keep]
    if len(t) < 8:
        raise ValueError("At least eight readings required")
    f = Result(t=t, E=E, ok=False, tau=np.nan, logTau=np.nan, rate=np.nan)
    if dose == 0:
        return f
    u = t - t[0]
    dt = np.median(np.diff(t))

    def trial(q):
        A = np.column_stack((np.ones(len(t)), np.exp(-u / np.exp(q))))
        b = np.linalg.lstsq(A, E, rcond=None)[0]
        return b, E - A @ b

    q = minimize_scalar(
        lambda q: np.linalg.norm(trial(q)[1]) ** 2,
        bounds=np.log([dt / 10, 10 * u[-1]]),
        method="bounded",
        options={"xatol": 1e-10},
    ).x
    tau = np.exp(q)
    (plateau, amp), res = trial(q)
    ex = np.exp(-u / tau)
    J = np.column_stack((np.ones_like(u), ex, amp * ex * u / tau**2))
    if (
        abs(amp) < 5 * noise
        or tau < 2 * dt
        or u[-1] < 3 * tau
        or np.linalg.matrix_rank(J) < 3
    ):
        return f
    f.Einf, f.amp, f.tau, f.rate = plateau, amp, tau, 1 / tau
    f.residual, f.fitted, f.ok = res, E - res, True
    R = np.linalg.qr(J, mode="r")
    f.cov = (
        (res @ res) / (len(t) - 3) * np.linalg.solve(R, np.linalg.solve(R.T, np.eye(3)))
    )
    f.seTau = np.sqrt(f.cov[2, 2])
    r = (E - plateau) / amp
    f.logMask = r > 3 * noise / abs(amp)
    f.logY = np.log(r[f.logMask])
    if len(f.logY) >= 3:
        f.logLine = np.polyfit(t[f.logMask], f.logY, 1)
        if f.logLine[0] < 0:
            f.logTau = -1 / f.logLine[0]
    return f
