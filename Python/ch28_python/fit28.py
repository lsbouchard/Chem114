"""Cross-check derivatives, profile intervals and five optimization paths."""
from types import SimpleNamespace
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from decay28 import decay28
from model28 import model28
from profile28 import profile28
from solve28 import solve28


def fit28():
    t, y, s = decay28()
    def fun(p):
        return model28(p, t, y, s)
    p0 = np.array([420., 3., 20.])
    lo, hi = [-np.inf, 0, -np.inf], [np.inf]*3
    _, J, H = fun(p0)
    Jfd, Hfd = np.empty_like(J), np.empty_like(H)
    for j in range(3):
        h = 1e-5*max(1, abs(p0[j]))
        v = np.eye(3)[j]*h
        rp, Jp, _ = fun(p0+v)
        rm, Jm, _ = fun(p0-v)
        Jfd[:, j] = (rp-rm)/(2*h)
        Hfd[:, j] = (Jp.T @ rp-Jm.T @ rm)/(2*h)
    err = [np.linalg.norm(x-fd)/np.linalg.norm(x) for x, fd in [(J, Jfd), (H, Hfd)]]
    print("Relative derivative errors", err)
    assert max(err)<1e-7 and np.linalg.norm(H-H.T)<1e-10

    def Q(b):
        return profile28(b, t, y, s)[0]
    b = minimize_scalar(Q, bounds=(.2, 10), method="bounded", options={"xatol": 1e-10}).x
    q, pref = profile28(b, t, y, s)
    _, J, H = fun(pref)
    R = np.linalg.qr(J, mode="r")
    V = np.linalg.solve(R, np.linalg.solve(R.T, np.eye(3)))
    se = np.sqrt(np.diag(V))
    corr = V/np.outer(se, se)
    def delta(tau):
        return Q(tau)-q-3.841459
    ci = np.array([brentq(delta, .2, b), brentq(delta, b, 10)])
    truth = np.array([500., 2., 40.])
    print("Estimate, SE, realized error", np.column_stack([pref, se, pref-truth]))
    print("Correlation", corr)
    print("Chi-square, reduced, CI, rate, rate SE", q, q/97, ci, 1/b, se[1]/b**2)
    print("Observed curvature SE", np.sqrt(np.diag(np.linalg.inv(H))))
    paths = []
    for method in ("sd", "newton", "gn", "lev", "lm"):
        p, path, info = solve28(fun, p0, method, lo, hi)
        print(method, info)
        assert info.status=="converged" and abs(info.chi2-q)<1e-8
        assert np.all(np.diff(path[:, 3])<0) and abs((p-pref)/se).max()<1e-4
        for row in path:
            assert abs(np.sum(fun(row[:3])[0]**2)-row[3])<1e-8
        paths.append(path)

    clean = 500*np.exp(-t/2)+40
    p, _, info = solve28(lambda p: model28(p, t, clean, s), p0, "lm", lo, hi)
    assert info.status=="converged" and abs(p-truth).max()<1e-4
    _, path, info = solve28(fun, [600, 10, 10], "lm", lo, hi)
    print("Poor start", info)
    assert info.rejects>0 and np.all(np.diff(path[:, 3])<0) and abs(info.chi2-q)<1e-7
    grid = np.linspace(1.5, 3, 250)
    profile = np.array([Q(x) for x in grid])
    return SimpleNamespace(t=t, y=y, s=s, p=pref, se=se, ci=ci, q=q, V=V, paths=paths,
                           grid=grid, profile=profile)


if __name__ == "__main__":
    fit28()
