"""Exact reaction paths, noisy Brownian observations and particle filtering."""
from types import SimpleNamespace
import numpy as np


def kinetics31(show=True):
    rng = np.random.default_rng(130)
    time = np.arange(251)*.02
    paths = np.zeros((len(time), 3))
    for col, N in enumerate([10, 100, 10000]):
        n, t, i = N, 0., 0
        while i < time.size:
            total = .8*n+.2*(N-n)
            t += rng.exponential(1/total)
            # Fill in observations before the next reaction.
            while i < time.size and time[i] < t:
                paths[i, col] = n/N
                i += 1
            n += -1 if rng.random()*total < .8*n else 1
    assert paths.min() >= 0 and paths.max() <= 1

    count = np.empty(5000)
    for k in range(len(count)):
        n, t = 10, 0.
        while True:
            total = .8*n+.2*(10-n)
            t += rng.exponential(1/total)
            if t > 1:
                break
            n += -1 if rng.random()*total < .8*n else 1
        count[k] = n
    p = .2+.8*np.exp(-1)
    print("Observed mean and variance, then theory", count.mean(), count.var(ddof=1), 10*p, 10*p*(1-p))
    assert abs(count.mean()-10*p)<.12 and abs(count.var(ddof=1)-10*p*(1-p))<.25

    dt, diffu, s, steps = .02, .20, .06, 100
    scale = np.sqrt(2*diffu*dt)
    X = np.vstack([np.zeros(2000), np.cumsum(scale*rng.normal(size=(steps, 2000)), axis=0)])
    Y = X+s*rng.normal(size=X.shape)
    v = np.diff(Y, axis=0)
    ms = np.mean(v**2)
    lag = np.mean(v[:-1]*v[1:])
    est = np.array([ms, ms+2*lag])/(2*dt)
    print("Uncorrected and lag-corrected diffusivity", est)
    assert abs(est[1]-diffu)<.015

    # Compare a bootstrap particle filter with the exact Gaussian update.
    obs = Y[:, 0]
    m = P = 0.
    part = np.zeros(3000)
    filtered, neff, reference = np.zeros((3, steps))
    for k in range(steps):
        part += scale*rng.normal(size=part.size)
        ell = -.5*((part-obs[k+1])/s)**2
        w = np.exp(ell-ell.max())
        w /= w.sum()
        filtered[k] = w @ part
        neff[k] = 1/(w @ w)
        # Systematic resampling uses one shared random offset.
        c = np.cumsum(w)
        c[-1] = 1.
        u = (np.arange(part.size)+rng.random())/part.size
        part = part[np.searchsorted(c, u, side="right")]
        P += 2*diffu*dt
        gain = P/(P+s**2)
        m += gain*(obs[k+1]-m)
        P *= 1-gain
        reference[k] = m
    assert np.sqrt(np.mean((filtered-reference)**2)) < .012
    if show:
        import matplotlib.pyplot as plt
        fig, (a, b) = plt.subplots(2, 1, figsize=(8, 6), layout="constrained")
        a.step(time, paths, where="post")
        a.plot(time, .2+.8*np.exp(-time), "k")
        a.legend(["10", "100", "10000", "Mean"])
        a.set(xlabel="Time (s)", ylabel="A fraction")
        b.plot(dt*np.arange(1, steps+1), np.column_stack([obs[1:], filtered, reference]))
        b.set(xlabel="Time (s)", ylabel="Position (µm)")
        b.legend(["Observed", "Particles", "Gaussian"])
        plt.show()
    return SimpleNamespace(time=time, paths=paths, count=count, est=est, X=X[:, 0],
                           obs=obs, filter=filtered, reference=reference, neff=neff)


if __name__ == "__main__":
    kinetics31()
