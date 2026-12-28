"""Linear regression, scaled least squares, gradient steps and polynomial fits."""
from types import SimpleNamespace
import numpy as np
from solve28 import solve28


def line28():
    rng = np.random.default_rng(114)
    x = np.linspace(0, 1, 10000)
    y = 10+5*x+rng.normal(size=x.size)
    xc = x-x.mean()
    b1 = (xc @ (y-y.mean()))/(xc @ xc)
    b0 = y.mean()-b1*x.mean()
    X = np.column_stack([np.ones(x.size), x])
    assert np.linalg.norm([b0, b1]-np.linalg.lstsq(X, y, rcond=None)[0]) < 1e-10
    print("Problem 204", b0, b1)

    t = np.linspace(0, 10, 100)
    s = 5+t
    y = 2+20*t+s*rng.normal(size=t.size)
    X = np.column_stack([np.ones(t.size), t])
    D = X/s[:, None]
    beta = np.linalg.lstsq(D, y/s, rcond=None)[0]
    J, H = -D, D.T @ D
    p = np.array([3., 30.])
    r = (y-X @ p)/s
    assert np.linalg.norm(p+np.linalg.lstsq(J, -r, rcond=None)[0]-beta)<1e-10
    bound = 2/np.linalg.eigvalsh(H).max()
    eta = .9*bound
    path = np.zeros((201, 3))
    for j in range(201):
        r = (y-X @ p)/s
        path[j] = [*p, r @ r]
        if j<200:
            p -= eta*(J.T @ r)
    assert np.all(np.diff(path[:, 2])<=1e-10)
    def residual(q):
        return (y-X @ q)/s, J
    bl, _, info = solve28(residual, [3, 30], "lm", [-np.inf]*2, [np.inf]*2)
    assert np.linalg.norm(bl-beta)<1e-4 and info.status=="converged"
    print("Line, chi-square, step bound, step, last pair", beta, np.sum(residual(beta)[0]**2), bound, eta, p)

    j = np.arange(1, 101)
    z = (j-50.5)/50
    Y = (10*j+60*rng.normal(size=100))[:, None]+np.column_stack([np.zeros(100), .1*j**2, 50*np.sin(.2*j)])
    fits = [np.column_stack([np.polyval(np.polyfit(z, col, d), z) for col in Y.T]) for d in [1, 2, 7]]
    print("RSS by degree 1, 2, 7", np.array([((Y-fit)**2).sum(0) for fit in fits]))
    return SimpleNamespace(x=t, y=y, s=s, beta=beta, path=path, z=j, Y=Y,
                           line=fits[0], quad=fits[1], poly=fits[2])


if __name__ == "__main__":
    line28()
