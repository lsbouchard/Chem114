"""Compare rotational line assignments with and without the cubic term."""

import numpy as np
from scipy.stats import f
from types import SimpleNamespace as Result


def s2fit(m, nu, species, show=True):
    ix = np.argsort(m)
    m, nu = np.array(m)[ix], np.array(nu)[ix]
    if species == "CO2" and not np.all(m % 2 == (m > 0)):
        raise ValueError("Check CO2 assignments")
    n = len(m)
    X = np.column_stack((np.ones(n), 2 * m, -m * (m + 1), -4 * m**3))
    r = Result(m=m, nu=nu, index=ix)
    for k in (3, 4):
        A = X[:, :k]
        Q, R = np.linalg.qr(A)
        if np.linalg.cond(R) > 1e11:
            raise ValueError("Ill-conditioned assignments")
        b = np.linalg.solve(R, Q.T @ nu)
        e = nu - A @ b
        sse = e @ e
        C = sse / (n - k) * np.linalg.solve(R, np.linalg.solve(R.T, np.eye(k)))
        w = np.zeros(k)
        w[1] = 1
        if species == "HX":
            w[2] = 0.5
        result = Result(
            b=b,
            C=C,
            se=np.sqrt(np.diag(C)),
            resid=e,
            sse=sse,
            df=n - k,
            B=w @ b,
            uB=np.sqrt(w @ C @ w),
        )
        if k == 3:
            r.quad = result
        else:
            r.cubic = result
    r.F = (
        max(0, (r.quad.sse - sse) / (sse / (n - 4)))
        if np.linalg.norm(e) > 100 * np.spacing(np.linalg.norm(nu))
        else np.nan
    )
    r.p = f.sf(r.F, 1, n - 4)
    if show:
        from matplotlib import pyplot as plt

        print(r.quad.b, r.cubic.b, r.F, r.p)
        fig, ax = plt.subplots(2, 1)
        ax[0].plot(m, nu, "o", m, X @ b, "-")
        ax[0].set_ylabel("Wavenumber (cm⁻¹)")
        ax[1].plot(m, r.quad.resid, "s", m, e, "o")
        ax[1].legend(["Quadratic", "Cubic"])
        ax[1].axhline(0, color="black")
        ax[1].set(xlabel="Signed index m", ylabel="Residual (cm⁻¹)")
        plt.show()
    return r
