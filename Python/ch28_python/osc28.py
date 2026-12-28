"""Fit an instrument pickup. Compare profile, local, global and hybrid searches."""
from types import SimpleNamespace
import numpy as np
from scipy.optimize import minimize_scalar
from solve28 import solve28
from search28 import search28


def wave(p, t, y, s):
    a, b, f = p
    c, v = np.cos(2*np.pi*f*t), np.sin(2*np.pi*f*t)
    r = (y-a*c-b*v)/s
    J = -np.column_stack([c, v, 2*np.pi*t*(-a*v+b*c)])/s
    return r, J


def osc28():
    t, s = np.arange(100)/50, .2
    angle = 2*np.pi*3.2*t
    y = 1.5*np.cos(angle)-.7*np.sin(angle)+s*np.random.default_rng(114).normal(size=t.size)
    def fun(p):
        return wave(p, t, y, s)
    def initial(f):
        z = 2*np.pi*f*t
        D = np.column_stack([np.cos(z), np.sin(z)])
        return np.r_[np.linalg.lstsq(D, y, rcond=None)[0], f]
    def Q(f):
        return np.sum(fun(initial(f))[0]**2)
    grid = np.linspace(1, 6, 1001)
    profile = np.array([Q(f) for f in grid])
    j = profile.argmin()
    f = minimize_scalar(Q, bounds=(grid[j-1], grid[j+1]), method="bounded",
                        options={"xatol": 1e-11}).x
    ref, q = initial(f), Q(f)
    print("Profile fit", ref, q)
    p = np.array([1, -.4, 3])
    _, J = fun(p)
    for j, v in enumerate(1e-6*np.eye(3)):
        test = (fun(p+v)[0]-fun(p-v)[0])/2e-6
        assert np.linalg.norm(test-J[:, j])<1e-6

    def loss(P):
        z = 2*np.pi*P[:, 2:3]*t
        return np.sum(((y-P[:, :1]*np.cos(z)-P[:, 1:2]*np.sin(z))/s)**2, axis=1)
    lo, hi = [-3, -3, 1], [3, 3, 6]
    local, globalfit, hybrid = np.empty((5, 8)), np.empty((5, 5)), np.empty((5, 4))
    for j, f0 in enumerate([1.4, 2.5, 3.1, 3.4, 5.3]):
        p, path, info = solve28(fun, initial(f0), "gn", lo, hi)
        local[j] = [f0, *p, info.chi2, info.steps, info.calls, path[-1, 4]]
        if j==2:
            example = path
        v, B, _ = search28("ga", loss, lo, hi, 5050, j+1)
        assert abs(B[-1]-np.sum(fun(v)[0]**2))<1e-8
        hit = np.flatnonzero(B<=q+1)
        globalfit[j] = [*v, B[-1], hit[0]+1 if hit.size else np.nan]
        w, _, polish = solve28(fun, v, "lm", lo, hi)
        hybrid[j] = [w[2], polish.chi2, polish.steps, polish.calls]
        print("GN", info.status, "polish", polish.status)
    print("Local, global, hybrid fits and example path")
    for result in (local, globalfit, hybrid, example):
        print(result)
    previous = example[-6:-1, 3].mean()
    change = abs(example[-1, 3]-previous)/previous
    print("Previous five mean and relative change", previous, change)
    print("Fits within one chi-square unit", [sum(z<=q+1) for z in (local[:, 4], globalfit[:, 3], hybrid[:, 1])])
    assert np.all(hybrid[:, 1]<=q+1)
    return SimpleNamespace(t=t, y=y, ref=ref, grid=grid, profile=profile, local=local,
                           hybrid=hybrid, globalfit=globalfit, q=q, example=example)


if __name__ == "__main__":
    osc28()
