"""Profile lifetime intervals calibrated by repeated experiments."""
from types import SimpleNamespace
import numpy as np
from scipy.linalg import solve_triangular


def coverage27(B=10000, show=True):
    assert isinstance(B, int) and B >= 1
    t, sigma = np.arange(207)*.5, .11
    rng = np.random.default_rng(226)
    Y = 4.75*np.exp(-t[:, None]/10)+sigma*rng.normal(size=(207, B))
    # F maps each raw trace to its overlapping nine-point averages.
    F = np.lib.stride_tricks.sliding_window_view(np.eye(t.size), 9, axis=0).mean(axis=-1)
    L = np.linalg.cholesky(F @ F.T)
    white = solve_triangular(L, F, lower=True)
    assert np.linalg.norm(white @ white.T-np.eye(199)) < 1e-9
    grid = np.linspace(8, 12, 401)
    fits, tab = np.zeros((B, 3)), np.zeros((3, 4))
    for i, M in enumerate([np.eye(t.size), 3*F, white]):
        # Remove the intercept, then profile over the amplitude by projection.
        u = M @ np.ones_like(t)
        u /= np.linalg.norm(u)
        X = M @ np.exp(-t[:, None]/grid)
        X -= np.outer(u, u @ X)
        X /= np.linalg.norm(X, axis=0)
        Z = M @ Y
        Z -= np.outer(u, u @ Z)
        gain = ((X.T @ Z)/sigma)**2
        k = gain.argmax(axis=0)
        assert np.all((k > 0) & (k < grid.size-1)), "Expand the lifetime grid"
        left, top, right = [gain[k+j, np.arange(B)] for j in (-1, 0, 1)]
        curv = 2*top-left-right
        assert np.all(curv > 0)
        offset = (right-left)/(2*curv)
        fits[:, i] = grid[k]+.01*offset
        drop = top-gain[200]+.5*curv*offset**2
        tab[i] = [fits[:, i].mean(), fits[:, i].std(ddof=int(B>1)),
                  np.mean(.01*np.sqrt(2/curv)), np.mean(drop<=3.841459)]
    print("Mean, empirical SD, mean local SE (ms), profile coverage")
    print(tab)
    if show:
        import matplotlib.pyplot as plt
        plt.bar(["Raw", "Naive", "Covariance"], 100*tab[:, 3])
        plt.ylim(0, 100)
        plt.ylabel("Coverage (%)")
        plt.show()
    return SimpleNamespace(tab=tab, fits=fits)


if __name__ == "__main__":
    coverage27()
