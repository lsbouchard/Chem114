"""Metropolis sampling, reweighting, Gibbs and Hamiltonian sampling."""
from types import SimpleNamespace
import numpy as np


def ensemble30(show=True):
    rng = np.random.default_rng(129)
    def energy(x):
        return 12*(x**2-1)**2

    # In the last two chains occasionally propose an exact change of well.
    M = 24000
    x = np.empty((M, 4))
    x[0] = [-1, 1, -1, 1]
    for j in range(1, M):
        r = x[j-1]
        z = r+.13*rng.normal(size=4)
        if rng.random()<.1:
            z[2:] = -r[2:]
        take = np.log(rng.random(4))<energy(r)-energy(z)
        x[j] = np.where(take, z, r)
    indicator = x[4000:]>0
    occ = indicator.mean(0)
    batch = indicator.reshape(40, 500, 4).mean(axis=1)
    se = batch.std(0, ddof=1)/np.sqrt(40)
    ess = np.divide(indicator.var(0, ddof=1), se**2, out=np.full(4, np.nan), where=se>0)
    print("Right-well occupancy, batch SE and effective sample sizes")
    print(np.vstack([occ, se, ess]))
    assert np.all(abs(occ[2:]-.5)<.10)

    # Lower the barrier, then reweight to the original energy.
    def bias(x):
        return 2*(x**2-1)**2
    a = np.empty(M)
    a[0] = -1
    for j in range(1, M):
        r = a[j-1]
        z = r+.55*rng.normal()
        a[j] = z if np.log(rng.random())<bias(r)-bias(z) else r
    a = a[4000:]
    logw = bias(a)-energy(a)
    w = np.exp(logw-logw.max())
    w /= w.sum()
    right = w @ (a>0)
    assert abs(right-.5)<.12

    # Estimate the free energy of translating a harmonic well.
    s = rng.normal(size=(20000, 1))
    h = -.5*(s-[.5, 2, 4])**2-.7+.5*s**2
    top = h.max(0)
    weights = np.exp(h-top)
    df = -top-np.log(weights.mean(0))
    nw = weights.sum(0)**2/(weights**2).sum(0)
    print("Free energy (kBT), effective weight counts", df, nw)
    assert abs(df[0]-.7)<.04

    rho = .9
    g = np.zeros((10000, 2))
    sd = np.sqrt(1-rho**2)
    for j in range(1, len(g)):
        g[j, 0] = rho*g[j-1, 1]+sd*rng.normal()
        g[j, 1] = rho*g[j, 0]+sd*rng.normal()
    assert abs(np.mean(g[:, 0]*g[:, 1])-rho)<.2

    # Standard normal target, eight leapfrog steps per proposal.
    q, step = 0, .18
    trace = np.empty(6000)
    for j in range(len(trace)):
        z, p = q, rng.normal()
        E = (z**2+p**2)/2
        for _ in range(8):
            p -= step*z/2
            z += step*p
            p -= step*z/2
        if np.log(rng.random())<E-(z**2+p**2)/2:
            q = z
        trace[j] = q
    assert abs(trace.std(ddof=1)-1)<.05
    if show:
        import matplotlib.pyplot as plt
        fig, (ax, bx) = plt.subplots(2, 1, layout="constrained")
        ax.plot(x[:, :2])
        ax.set(ylabel="Local x")
        bx.plot(x[:1000, 2])
        bx.set(xlabel="Step", ylabel="With flips")
        plt.show()
    return SimpleNamespace(chain=x, occ=occ, se=se, ess=ess, a=a, w=w, right=right,
                           df=df, nw=nw, g=g, hmc=trace)


if __name__ == "__main__":
    ensemble30()
