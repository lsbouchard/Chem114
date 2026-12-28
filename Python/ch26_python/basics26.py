"""Arrays, reversible exchange, outlier diagnostics and sample averages."""
from types import SimpleNamespace
import numpy as np
from scipy.linalg import expm


def basics26():
    a = np.array([4, 7, 10, 12, 18, 8, 7, 6, 4.5, 2.7, 13.8])
    print(a.mean(), np.median(a), a.std(ddof=1), np.percentile(a, 10, method="hazen"))
    U, V = np.array([[1, 2], [3, 4]]), np.array([[5, 6], [7, 8]])
    assert np.array_equal(U @ V, [[19, 22], [43, 50]])
    assert np.array_equal(U * V, [[5, 12], [21, 32]])
    assert np.array_equal(U @ [6, 8], [22, 50])
    assert np.array_equal(U**V, [[1, 64], [2187, 65536]])
    z = np.array([1+2j, 3-4j])
    assert np.vdot(z, z) == 30 and z @ z != 30

    K = np.array([[-.8, .2], [.8, -.2]])
    t = np.linspace(0, 6, 121)
    c = np.array([expm(ti*K) @ [1, 0] for ti in t])
    assert np.max(abs(c.sum(axis=1)-1)) < 1e-12
    assert np.max(abs(c[:, 0]-(.2+.8*np.exp(-t)))) < 1e-12
    err = np.zeros((46, 2))
    for i, scale in enumerate([1, 6]):
        M = scale*K
        ref = expm(M)
        term = total = np.eye(2)
        for j in range(46):
            err[j, i] = np.linalg.norm(total-ref)
            term = term @ M/(j+1)
            total = total+term
        print("First order below 1e-8, error at order 10", np.flatnonzero(err[:, i]<1e-8)[0], err[10, i])

    rng = np.random.default_rng(114)
    clean = 20+rng.normal(size=100)
    W = np.column_stack([clean, clean])
    W[49, 1] = 1e6
    med = np.median(W, axis=0)
    raw = np.median(abs(W-med), axis=0)
    robust = raw/.674489750196082
    flag = abs(W[:, 1]-med[1]) > 5*robust[1]
    print(np.vstack([W.mean(0), W.std(0, ddof=1), med, raw, robust]))
    print("Flagged observations (one-based)", np.flatnonzero(flag)+1)
    assert flag[49]
    x = np.sin(2*np.pi*rng.random(10000))
    running = np.cumsum(np.column_stack([x, x**2]), axis=0)/np.arange(1, len(x)+1)[:, None]
    means = np.column_stack([rng.random((10000, n)).mean(axis=1) for n in (1, 2, 3, 100)])
    print("Running averages", running[-1], "SD of means", means.std(0, ddof=1))
    return SimpleNamespace(t=t, c=c, err=err, W=W, means=means, run=running)


if __name__ == "__main__":
    basics26()
