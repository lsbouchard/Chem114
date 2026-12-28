"""Sampling, rare events, variance reduction and randomized Sobol points."""
from types import SimpleNamespace
import numpy as np


def sobol_pair(n):
    """Build two-dimensional Sobol points as 24-bit fixed-point integers."""
    assert 1 <= n <= 2**24
    v = np.zeros((24, 2), dtype=np.uint32)
    v[:, 0] = 2**np.arange(23, -1, -1)
    v[0, 1] = v[0, 0]
    for k in range(1, 24):
        v[k, 1] = v[k-1, 1] ^ (v[k-1, 1] >> 1)
    q = np.zeros((n, 2), dtype=np.uint32)
    for j in range(1, n):
        k = (j & -j).bit_length()-1  # number of trailing zero bits
        q[j] = q[j-1] ^ v[k]
    assert all(np.unique(col).size == n for col in q.T)
    return q


def sample29(show=True):
    rng = np.random.default_rng(128)
    n = 20000
    wait = -np.log1p(-rng.random(n))/.25
    x = rng.random(n)
    keep = rng.random(n)<4*x*(1-x)
    accepted = x[keep]
    C = np.array([[4, 1.2], [1.2, 1]])
    pair = [20, 5]+rng.normal(size=(n, 2)) @ np.linalg.cholesky(C).T
    assert abs(accepted.mean()-.5)<.015 and abs(keep.mean()-2/3)<.02
    assert np.linalg.norm(np.cov(pair.T)-C)<.25
    plain = rng.exponential(size=n)>8
    weighted = 4*np.exp(-.75*wait)*(wait>8)
    a = np.column_stack([plain, weighted])
    report = np.vstack([a.mean(axis=0), a.std(axis=0, ddof=1)/np.sqrt(n)])
    print("Rare event estimates and standard errors", report)
    assert abs(weighted.mean()-np.exp(-8))<6*report[1, 1]

    B = m = 256
    U = rng.random((m, B))
    v = U[:m//2]
    strata = (np.arange(m)[:, None]+U)/m
    def g(x):
        return np.exp(-2*x)
    runs = np.column_stack([z.mean(axis=0) for z in
                            [g(U), (g(v)+g(1-v))/2, g(U)+.8*(U-.5), g(strata)]])
    exact = (1-np.exp(-2))/2
    err = np.sqrt(((runs-exact)**2).mean(axis=0))
    print("Integration RMSE", err)
    assert np.all(err[1:]<err[0])

    net = sobol_pair(m)
    val = np.empty((B, 2))
    for j in range(B):
        shift = rng.integers(2**24, size=2, dtype=np.uint32)
        z = (net ^ shift)/2**24
        val[j] = [np.exp(-points.sum(axis=1)).mean() for points in (rng.random((m, 2)), z)]
    target = (1-np.exp(-1))**2
    assert np.all(abs(val.mean(0)-target)<6*val.std(0, ddof=1)/np.sqrt(B))
    if show:
        import matplotlib.pyplot as plt
        fig, (ax, bx) = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
        ax.plot(*(net/2**24).T, '.')
        ax.set(aspect="equal", xlabel="u", ylabel="v")
        bx.semilogy(["Plain", "Pairs", "Control", "Strata"], err, 'o')
        bx.set(ylabel="RMSE")
        plt.show()
    return SimpleNamespace(a=a, runs=runs, err=err, exact=exact, net=net/2**24,
                           val=val, pair=pair, accepted=accepted, report=report)


if __name__ == "__main__":
    sample29()
