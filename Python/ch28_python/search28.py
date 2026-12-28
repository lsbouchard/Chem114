"""Genetic search and simulated annealing under a common evaluation budget."""
import numpy as np


def search28(method, f, lo, hi, N, seed, cfg=None):
    """Evaluate f on rows and return best point, running record, and trial history.

    Each history row stores trial coordinates, trial cost and (SA only) current cost.
    """
    rng = np.random.default_rng(seed)
    lo, hi = np.atleast_1d(lo, hi)
    span, d = hi-lo, len(lo)
    assert np.all(span>0) and N>=1
    H = np.full((N, d+2), np.nan)
    if method=="sa":
        temp, alpha, s = cfg if cfg is not None else (12, .999, .4)
        assert temp>0 and 0<alpha<=1 and s!=0
        x = rng.uniform(lo, hi)
        fx = f(x[None, :])[0]
        H[0] = [*x, fx, fx]
        for j in range(1, N):
            dx = s*rng.normal(size=d) if s>0 else rng.uniform(s, -s, d)
            # Reflect proposals at the box boundaries.
            z = hi-abs((x+dx-lo)%(2*span)-span)
            fz = f(z[None, :])[0]
            log_u = np.log1p(-rng.random())
            if fz <= fx or log_u*temp < fx-fz:
                x, fx = z, fz
            H[j] = [*z, fz, fx]
            temp = max(np.finfo(float).tiny, temp*alpha)
    else:
        assert method=="ga"
        m, crossover, mutation = cfg if cfg is not None else (50, .8, .01)
        assert N % m == 0
        X = rng.uniform(lo, hi, (m, d))
        Y = f(X)
        H[:m, :d+1] = np.column_stack([X, Y])
        for j in range(m, N, m):
            # Each child draws two parents through independent tournaments.
            a, b = rng.integers(m, size=(2, 2*m))
            winners = np.where(Y[b]<Y[a], b, a)
            A, D = np.split(X[winners], 2)
            mix = rng.random((m, 1))<crossover
            Z = A+mix*rng.uniform(-.25, 1.25, (m, d))*(D-A)
            flip = rng.random((m, d))<mutation
            X = np.clip(np.where(flip, rng.uniform(lo, hi, (m, d)), Z), lo, hi)
            Y = f(X)
            H[j:j+m, :d+1] = np.column_stack([X, Y])
    assert np.isfinite(H[:, d]).all()
    return H[H[:, d].argmin(), :d], np.minimum.accumulate(H[:, d]), H
