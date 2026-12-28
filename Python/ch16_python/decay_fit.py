"""Exponential decay. Time in s, voltage in mV."""

import numpy as np

t = np.array([0, 0.5, 1, 1.5, 2, 3, 4, 6, 8])
y = np.array([1.310, 0.975, 0.772, 0.566, 0.481, 0.283, 0.222, 0.127, 0.120])
s = 0.015


def residual(b):
    return (y - b[0] * np.exp(-b[1] * t) - b[2]) / s


def jacobian(b):
    a = np.exp(-b[1] * t)
    return np.column_stack([-a, b[0] * t * a, -np.ones_like(t)]) / s


def decay_fit():
    b = np.array([1, 0.4, 0.15])
    mu = 0.1
    for trial in range(100):
        R, M = residual(b), jacobian(b)
        scale = np.linalg.norm(M, axis=0)
        if np.any(scale == 0):
            raise ValueError("Zero sensitivity")
        if max(abs(M.T @ R / scale)) < 1e-7:
            break
        A = np.vstack([M, np.sqrt(mu) * np.diag(scale)])
        h = np.linalg.lstsq(A, np.r_[-R, 0, 0, 0], rcond=None)[0]
        predicted = -2 * R @ (M @ h) - np.sum((M @ h) ** 2)
        rho = -np.inf
        if predicted > 0 and b[1] + h[1] > 0:
            rho = (R @ R - np.sum(residual(b + h) ** 2)) / predicted
        if rho > 0.1:
            b += h
        if rho < 0.25:
            mu *= 4
        elif rho > 0.75:
            mu /= 2
    else:
        raise RuntimeError("Check convergence")
    T = np.linalg.qr(jacobian(b))[1]
    if np.linalg.cond(T) > 1e10:
        raise ValueError("Inspect rank and units")
    W = np.linalg.inv(T)
    return b, W @ W.T, trial


if __name__ == "__main__":
    b, V, n = decay_fit()
    print("Estimate and standard error", np.c_[b, np.sqrt(V.diagonal())], sep="\n")
    print(
        "Trials, chi-square, half-life (s)",
        n,
        np.sum(residual(b) ** 2),
        np.log(2) / b[1],
    )
