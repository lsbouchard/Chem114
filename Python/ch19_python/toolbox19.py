"""SciPy optimizer comparisons. Differential evolution and dual annealing
serve as library alternatives to MATLAB's toolbox-specific optimizers.
"""

import matplotlib.pyplot as plt
import numpy as np
from bench19 import banana, rastrigin
from fit19 import decay, fa, fb
from scipy.optimize import differential_evolution, direct, dual_annealing, minimize
from search19 import search19


def toolbox19():
    N = 5050
    traces = {}
    for name in ("sa", "ga"):
        traces[name] = search19(name, rastrigin, [-5] * 2, [5] * 2, N, 114)[1]

    def record(x):
        value = rastrigin(x[None, :])[0]
        if len(trace) < N:
            trace.append(value)
        return value

    bounds = [(-5, 5)] * 2
    trace = []
    differential_evolution(
        record, bounds, popsize=25, maxiter=120, seed=114, polish=False
    )
    traces["SciPy DE"] = np.minimum.accumulate(trace)
    trace = []
    dual_annealing(record, bounds, initial_temp=12, maxfun=N, seed=114)
    traces["SciPy DA"] = np.minimum.accumulate(trace)
    for name, v in traces.items():
        hits = np.flatnonzero(v <= 0.01)
        assert len(v) <= N and (np.diff(v) <= 0).all() and np.isfinite(v).all()
        print(name, len(v), v[-1], hits[0] + 1 if len(hits) else np.inf)
        plt.semilogy(np.arange(1, len(v) + 1), np.maximum(v, 1e-15), label=name)
    plt.xlabel("Evaluations")
    plt.ylabel("Lowest objective observed")
    plt.legend()

    def check(f, r):
        print(r.x, r.fun)
        assert abs(f(r.x) - r.fun) < 1e-9
        return np.r_[r.x, r.fun]

    for f, L in [
        (lambda x: rastrigin(x[None, :])[0], 5),
        (banana, 3),
        (fa, np.pi / 2),
        (fb, 10),
    ]:
        check(f, differential_evolution(f, [(-L, L)] * 2, seed=1))
    loss = decay()[-1]

    def chi(x):
        return loss(x[None, :])[0]

    box = [(0, 1000), (0.2, 10), (-100, 200)]
    r = differential_evolution(chi, box, seed=1, polish=False)
    params = check(chi, r)
    fit = minimize(chi, r.x, bounds=box, jac="3-point", options={"ftol": 1e-13})
    refined = check(chi, fit)
    print("Additional calls", fit.nfev)

    def bowl(x):
        return np.sum((x - [3, -2]) ** 2)

    q = check(bowl, minimize(bowl, [0, 0], method="Powell", bounds=bounds))
    assert q[-1] < 1e-8

    def wave(x):
        return np.sin(x[0]) * np.cos(x[1]) + x @ x / 100

    check(wave, direct(wave, [(-2, 2)] * 2, maxfun=30))

    def himmel(x):
        a, b = x
        return (a * a + b - 11) ** 2 + (a + b * b - 7) ** 2

    starts = np.random.default_rng(114).uniform(-5, 5, (20, 2))
    check(
        himmel,
        min((minimize(himmel, x, bounds=bounds) for x in starts), key=lambda r: r.fun),
    )

    def egg(x):
        a, b = x
        return -(b + 47) * np.sin(np.sqrt(abs(a / 2 + b + 47))) - a * np.sin(
            np.sqrt(abs(a - b - 47))
        )

    result = check(egg, differential_evolution(egg, [(-512, 512)] * 2, seed=114))
    return dict(
        traces=traces, decay=params, polished=refined, extraCalls=fit.nfev, egg=result
    )


if __name__ == "__main__":
    toolbox19()
    plt.show()
