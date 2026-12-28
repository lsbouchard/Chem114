"""Least squares with step rejection and a guard on the model domain."""
from types import SimpleNamespace
import numpy as np


def solve28(fun, p, method, lo, hi):
    """fun returns r, J and optionally H for half chi-square (required for Newton).

    The path records accepted parameter vectors, chi-square and scaled score.
    Bounds guard the domain. This routine seeks an interior stationary point.
    """
    assert method in ("sd", "gn", "newton", "lev", "lm")
    p, lo, hi = map(np.asarray, (p, lo, hi))
    assert p.ndim == 1 and p.shape == lo.shape == hi.shape
    def inside(z):
        return np.all(np.isfinite(z) & (lo<z) & (z<hi))
    assert inside(p)
    damped = method in ("lev", "lm")
    damping, calls, rejects, fallback = .001, 1, 0, 0
    path = []
    r, J = fun(p)[:2]
    while True:
        assert r.ndim == 1 and J.shape == (r.size, p.size)
        assert np.isfinite(r).all() and np.isfinite(J).all()
        g = J.T @ r
        scale = np.linalg.norm(J, axis=0)
        chi = r @ r
        score = abs(g/np.maximum(scale, np.finfo(float).eps)).max()
        path.append([*p, chi, score])
        if np.linalg.matrix_rank(J)<p.size:
            status = "rank"
            break
        if score < 1e-6:
            status = "converged"
            break
        if len(path)>2000:
            status = "limit"
            break

        if method == "sd":
            z = -g/scale**2
            step = z*(-g @ z)/np.linalg.norm(J @ z)**2
        elif method == "gn":
            step = np.linalg.lstsq(J, -r, rcond=None)[0]
        elif method == "newton":
            H = fun(p)[2]
            calls += 1
            if np.linalg.eigvalsh(H).min() <= 0 or np.linalg.cond(H, 1)>1e13:
                step = np.linalg.lstsq(J, -r, rcond=None)[0]
                fallback += 1
            else:
                step = np.linalg.solve(H, -g)

        for _ in range(40):
            if damped:
                D = np.diag(scale) if method=="lm" else np.eye(p.size)
                aug = np.vstack([J, np.sqrt(damping)*D])
                step = np.linalg.lstsq(aug, np.r_[-r, np.zeros(p.size)], rcond=None)[0]
            trial = p+step
            if inside(trial):
                rt, Jt = fun(trial)[:2]
                calls += 1
                if np.isfinite(Jt).all() and rt @ rt < chi:
                    p, r, J = trial, rt, Jt
                    damping = max(damping/10, 1e-14)
                    break
            rejects += 1
            if damped:
                damping *= 10
            else:
                step /= 2
        else:
            status = "stalled"
            break
    info = SimpleNamespace(status=status, steps=len(path)-1, calls=calls, rejects=rejects,
                           fallback=fallback, chi2=chi)
    return p, np.array(path), info
