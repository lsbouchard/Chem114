"""Two decay rates via least squares, bootstrap, MCMC and direct quadrature."""
from types import SimpleNamespace
import numpy as np
from scipy.optimize import minimize


def infer31(show=True):
    rng = np.random.default_rng(230)
    t, sigma = np.linspace(0, 6, 31), .018
    amplitudes = np.array([.65, .35])
    def model(q):
        return np.exp(-np.outer(t, np.exp(q))) @ amplitudes
    def fit(z, start):
        result = minimize(lambda q: np.sum(((model(q)-z)/sigma)**2), start,
                          method="Nelder-Mead", options={"xatol": 1e-9})
        assert result.success and result.x[0]<result.x[1], "Inspect failed or reversed fit"
        return result.x

    y = model(np.log([.3, 1.6]))+sigma*rng.normal(size=t.size)
    q = fit(y, np.log([.25, 2]))
    k, mu = np.exp(q), model(q)
    J = -t[:, None]*np.exp(-np.outer(t, k))*(k*amplitudes)/sigma
    C = np.linalg.inv(J.T @ J)
    L = np.linalg.cholesky(C)
    local = k*np.sqrt(np.diag(C))
    boot = np.array([np.exp(fit(mu+sigma*rng.normal(size=t.size), q)) for _ in range(300)])

    # Both the prior and the random walk are defined in log-rate coordinates.
    q0 = np.log([.3, 1.5])
    def logp(a):
        return -.5*(np.sum(((model(a)-y)/sigma)**2)+np.sum(((a-q0)/.8)**2))

    draw = np.empty((4, 10000, 2))
    accept = np.zeros(4)
    for r, start in enumerate([[-1, -1], [1, -1], [-1, 1], [1, 1]]):
        a = q+2*L @ start
        assert a[0]<a[1]
        score = logp(a)
        for j in range(10000):
            b = a+1.6*L @ rng.normal(size=2)
            if b[0]<b[1]:
                trial = logp(b)
                if np.log(rng.random()) < trial-score:
                    a, score = b, trial
                    accept[r] += 1
            draw[r, j] = np.exp(a)
    d = draw[:, 2000:]
    post = d.reshape(-1, 2)
    batch = post.reshape(-1, 200, 2).mean(1)
    se = batch.std(0, ddof=1)/np.sqrt(len(batch))
    means = d.mean(1)
    tab = np.column_stack([k, local, boot.std(0, ddof=1), post.mean(0), post.std(0, ddof=1), se])
    print("Fit, local SE, bootstrap SD, posterior mean, SD, MCSE")
    print(tab)
    assert np.all((accept>500) & (accept<8500))
    assert np.all(means.std(0, ddof=1) < .18*post.std(0, ddof=1))

    # Sum over the ordered half of an independent 301 by 301 grid.
    axis = np.linspace(-3, 2, 301)
    grid = axis[np.column_stack(np.triu_indices(len(axis), 1))]
    logw = np.array([logp(point) for point in grid])
    w = np.exp(logw-logw.max())
    check = (w/w.sum()) @ np.exp(grid)
    assert np.all(abs(post.mean(0)-check)<7*se+.001)
    if show:
        import matplotlib.pyplot as plt
        fig, (ax, bx) = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
        ax.plot(t, y, 'o', t, mu)
        ax.set(xlabel="Time (s)", ylabel="Signal")
        bx.plot(*post[::10].T, '.', alpha=.35)
        bx.set(xlabel="Slow rate (1/s)", ylabel="Fast rate (1/s)")
        plt.show()
    return SimpleNamespace(t=t, y=y, mu=mu, k=k, C=C, post=post, boot=boot,
                           tab=tab, means=means, check=check, accept=accept/10000)


if __name__ == "__main__":
    infer31()
