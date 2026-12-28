"""Search budgets, local traps, parameter scaling and a contaminated signal."""
from types import SimpleNamespace
import numpy as np
from decay28 import decay28
from search28 import search28


def explore28():
    def ras(x):
        return np.sum(x**2+20*np.sin(np.pi*x)**2, axis=-1)
    starts = [[3.6, -3.8], [.2, .3], [.45, .45], [.6, 0]]
    traces = np.zeros((81, 2, 4))
    for j, start in enumerate(starts):
        x = np.array(start)
        traces[0, :, j] = x
        for k in range(80):
            x = x-.002*(2*x+20*np.pi*np.sin(2*np.pi*x))
            traces[k+1, :, j] = x
        print("Start, point after 80 steps, cost", start, x, ras(x))

    B = np.empty((5050, 20, 2))
    for j in range(20):
        for i, method in enumerate(["sa", "ga"]):
            _, B[:, j, i], history = search28(method, ras, [-5, -5], [5, 5], 5050, j+1)
            if j==0 and i==0:
                sa = history
    print("Success counts, median records", (B[-1]<=.01).sum(0), np.median(B[-1], axis=0))
    assert np.all(np.diff(B, axis=0)<=0)

    # A zero gradient does not guarantee positive curvature.
    x = np.array([.48, 1.1])
    for _ in range(8):
        grad = 2*x+20*np.pi*np.sin(2*np.pi*x)
        x -= grad/(2+40*np.pi**2*np.cos(2*np.pi*x))
    print("Stationary point and diagonal curvature", x, 2+40*np.pi**2*np.cos(2*np.pi*x))

    t, y, s = decay28()
    def loss(P):
        fitted = P[:, :1]*np.exp(-t/P[:, 1:2])+P[:, 2:3]
        return np.sum(((y-fitted)/s)**2, axis=1)
    lo, hi = np.array([0, .2, -100]), np.array([1000, 10, 200])
    ga, Bg, _ = search28("ga", loss, lo, hi, 5050, 1)
    cfg = [50, .998, .04]
    anneal, Ba, _ = search28("sa", loss, lo, hi, 5050, 1, cfg)
    def scale(U):
        return lo+U*(hi-lo)
    normalized, Bn, _ = search28("sa", lambda U: loss(scale(U)), np.zeros(3), np.ones(3), 5050, 1, cfg)
    print("GA", ga, Bg[-1], "SA", anneal, Ba[-1], "scaled SA", scale(normalized), Bn[-1])

    # Add one corrupted point and compare L1 and L2 losses.
    recovery = 50*(1-2*np.exp(-.5*t))+10*np.random.default_rng(114).normal(size=t.size)
    recovery[4] += 200
    def residual(P):
        return P[:, :1]*(1-P[:, 1:2]*np.exp(-P[:, 2:3]*t))-recovery
    def L1(P):
        return abs(residual(P)).sum(axis=1)
    def L2(P):
        return (residual(P)**2).sum(axis=1)
    solutions = np.array([search28("ga", f, [0, 0, .05], [100, 4, 2], 5050, 1)[0] for f in (L1, L2)])
    print("Parameters and losses", np.column_stack([solutions, L1(solutions), L2(solutions)]))

    def multi(P):
        x = np.pi*P[:, 0]
        return np.sin(.01*x)+.25*np.sin(.05*x)+.15*np.sin(.12*x)
    u, rec, _ = search28("sa", multi, 60, 160, 600, 1, [1, .99, 5])
    print("One-dimensional SA, best setting and value", u, rec[-1])
    return SimpleNamespace(traces=traces, records=B, sa=sa, Bg=Bg, Ba=Ba, Bn=Bn,
                           recovery=recovery, p1=solutions[0], p2=solutions[1])


if __name__ == "__main__":
    explore28()
