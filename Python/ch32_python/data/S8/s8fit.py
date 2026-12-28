"""Fit two or four Lorentzian dips and propagate center covariance to pair observables."""

import numpy as np
from scipy.optimize import least_squares
from types import SimpleNamespace as Result


def s8fit(filename, guess, show=True):
    f, y = np.loadtxt(filename, delimiter=",").T
    x = f - f.mean()
    g = np.array(guess)
    m = len(g)
    w0 = np.min(np.diff(g)) / 2
    step = np.median(np.diff(f))
    if m not in (2, 4) or w0 <= 0 or step <= 0:
        raise ValueError("Check sweep and ordered center guesses")

    def trial(p):
        c, w = p[:m], np.exp(p[m:])
        t = (f[:, None] - c) / w
        L = 1 / (1 + 4 * t**2)
        X = np.column_stack((np.ones_like(x), x, -L))
        b = np.linalg.lstsq(X, y, rcond=None)[0]
        return y - X @ b, c, w, t, L, b

    # Profile the linear amplitudes and background. Try three initial widths.
    bounds = (
        np.r_[np.full(m, f[0]), np.full(m, np.log(step / 2))],
        np.r_[np.full(m, f[-1]), np.full(m, np.log(np.ptp(f)))],
    )
    fits = [
        least_squares(
            lambda p: trial(p)[0],
            np.r_[g, np.full(m, np.log(w0 * s))],
            bounds=bounds,
            xtol=1e-13,
            ftol=1e-13,
        )
        for s in (1, 0.53, 1.9)
    ]
    e, c, w, t, L, b = trial(
        min(
            (r for r in fits if r.success and np.all(np.diff(r.x[:m]) > 0)),
            key=lambda r: r.cost,
        ).x
    )
    A = b[2:]
    J = np.column_stack(
        (np.ones_like(x), x, -L, -8 * L**2 * t * (A / w), -8 * L**2 * t**2 * (A / w))
    )
    R = np.linalg.qr(J, mode="r")
    V = (
        (e @ e)
        / (len(y) - J.shape[1])
        * np.linalg.solve(R, np.linalg.solve(R.T, np.eye(len(R))))
    )
    C = V[2 + m : 2 + 2 * m, 2 + m : 2 + 2 * m]
    H = np.zeros((m, m))
    for j in range(m // 2):
        H[2 * j : 2 * j + 2, [j, m - 1 - j]] = [[0.5, 0.5], [-1, 1]]
    pairCov = H @ C @ H.T
    rms = np.sqrt(np.mean(e * e))
    flag = (
        any(np.diff(c) < (w[:-1] + w[1:]) / 2)
        or any(w < 3 * step)
        or any(A < 4 * rms)
        or any((c - w < f[0]) | (c + w > f[-1]))
    )
    r = Result(
        center=c,
        width=w,
        depth=A,
        centerCov=C,
        baseline=b[:2],
        pair=H @ c,
        pairCov=pairCov,
        se=np.sqrt(pairCov.diagonal()),
        MHz=f,
        voltage=y,
        fit=y - e,
        residual=e,
        rms=rms,
        flag=flag,
    )
    if show:
        import matplotlib.pyplot as plt

        print(np.column_stack((c, w)), np.column_stack((r.pair, r.se)))
        fig, ax = plt.subplots(2, 1, sharex=True)
        ax[0].plot(f, y, ".", f, r.fit, "-")
        ax[0].set_ylabel("Signal (V)")
        ax[1].plot(f, e, ".")
        ax[1].set(xlabel="Frequency (MHz)", ylabel="Residual (V)")
        plt.show()
    return r
