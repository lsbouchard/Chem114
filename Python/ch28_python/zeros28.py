"""Compare Newton iteration with a bracketed root finder."""
from types import SimpleNamespace
import numpy as np
from scipy.optimize import brentq


def newton(f, df, x):
    for k in range(51):
        if abs(f(x)) < 1e-11:
            return x, k
        if k == 50:
            break
        d = df(x)
        assert np.isfinite(d) and abs(d)>1e-12, "Unsafe slope"
        x -= f(x)/d
        assert np.isfinite(x), "Invalid iterate"
    raise RuntimeError("No convergence")


def zeros28():
    def cubic(x):
        return x**3-9*x**2+2*x+8
    def slope(x):
        return 3*x**2-18*x+2
    def g(x):
        return np.exp(-np.exp(-x))-x
    def dg(x):
        return np.exp(-x)*np.exp(-np.exp(-x))-1
    def compare(f, df, start, interval):
        x, k = newton(f, df, start)
        z, info = brentq(f, *interval, full_output=True)
        assert info.converged and abs(x-z)<1e-9
        print("Newton, steps, Brent, steps", x, k, z, info.iterations)
        return z
    roots = [compare(cubic, slope, x, pair) for x, pair in zip([-1., 2., 9.], [(-2, 0), (0, 2), (8, 9)])]
    fixed = compare(g, dg, .5, (0, 1))
    functions = [lambda x: x**2-2*x-3, lambda x: x**4-29*x**2-132,
                 lambda x: 5-2*x-np.exp(-x/4), lambda x: 9-4*x-x**2, lambda x: 2*x**2-x-8]
    brackets = [[(-2, 0), (2, 4)], [(-6, -5), (5, 6)], [(-16, -10), (0, 3)],
                [(-7, -4), (0, 3)], [(-3, 0), (0, 4)]]
    Z = np.empty((5, 2))
    for i, f in enumerate(functions):
        Z[i] = [brentq(f, *pair) for pair in brackets[i]]
        assert np.max(abs(f(Z[i]))) < 1e-8
    print(Z)
    return SimpleNamespace(roots=np.array(roots), fixed=fixed, Z=Z)


if __name__ == "__main__":
    zeros28()
