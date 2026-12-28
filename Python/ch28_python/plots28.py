"""Visualize fits, convergence, root brackets and search records."""
import numpy as np
import matplotlib.pyplot as plt


def plots28(A, B, E, G, H):
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    fit = B.p[0]*np.exp(-B.t/B.p[1])+B.p[2]
    a.plot(B.t, B.y, 'o', B.t, fit)
    a.set(xlabel="Time (s)", ylabel="Voltage (mV)")
    b.plot(B.t, (B.y-fit)/B.s, 'o')
    b.axhline(0, color="gray")
    b.set(xlabel="Time (s)", ylabel="Scaled residual")
    for path in B.paths:
        c.semilogy(np.maximum(path[:, 3]-B.q, 1e-12))
    c.legend(["SD", "Newton", "GN", "Lev", "LM"])
    c.set(xlabel="Accepted step", ylabel="Excess chi-square")
    d.plot(B.grid, B.profile-B.q)
    d.axhline(3.841459, ls="--", color="gray")
    d.set(xlabel="Lifetime (s)", ylabel="Profile increase")

    fig, axes = plt.subplots(2, 3, figsize=(12, 7), layout="constrained")
    ax = axes.flat[0]
    ax.plot(A.z, A.Y-A.line, '.')
    ax.axhline(0, color="gray")
    ax.set(xlabel="Setting", ylabel="Line residual")
    curves = [("Cubic", -2, 9, lambda x: x**3-9*x**2+2*x+8, E.roots),
              ("Quadratic", -2, 4, lambda x: x**2-2*x-3, E.Z[0]),
              ("Quartic", -6, 6, lambda x: x**4-29*x**2-132, E.Z[1]),
              ("Exponential equation", -16, 4, lambda x: 5-2*x-np.exp(-x/4), E.Z[2]),
              ("Fixed point", 0, 1, lambda x: np.exp(-np.exp(-x))-x, [E.fixed])]
    for ax, (name, lo, hi, f, roots) in zip(axes.flat[1:], curves):
        x = np.linspace(lo, hi, 500)
        ax.axhline(0, color="gray")
        ax.plot(x, f(x), roots, np.zeros_like(roots), 'o')
        ax.set(xlabel="x", ylabel=name)

    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    axis = np.linspace(-5, 5, 401)
    X, Y = np.meshgrid(axis, axis)
    Z = X**2+Y**2+20*(np.sin(np.pi*X)**2+np.sin(np.pi*Y)**2)
    a.contour(X, Y, Z, 18)
    a.plot(G.traces[:, 0, :], G.traces[:, 1, :], 'k.-')
    a.set(xlabel="x₁", ylabel="x₂")
    b.semilogy(np.arange(1, len(G.records)+1), np.median(G.records, axis=1))
    b.legend(["Annealing", "Genetic"])
    b.set(xlabel="Calls", ylabel="Median record")
    c.plot(H.grid, H.profile, H.local[:, 3], H.local[:, 4], 'o')
    c.set(xlabel="Frequency (Hz)", ylabel="Profile")
    z = 2*np.pi*H.ref[2]*H.t
    d.plot(H.t, H.y, '.', H.t, H.ref[0]*np.cos(z)+H.ref[1]*np.sin(z))
    d.set(xlabel="Time (s)", ylabel="Signal")
    plt.show()


if __name__ == "__main__":
    from lab28 import lab28
    plots28(*lab28(False))
