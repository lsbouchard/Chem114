import numpy as np


def derivatives(fun, z):
    u, v = 1e-4 * np.eye(2)
    d = np.array([fun(z + a) - fun(z - a) for a in (u, v)]) / 2e-4
    xx, yy = [(fun(z + a) - 2 * fun(z) + fun(z - a)) / 1e-8 for a in (u, v)]
    xy = (fun(z + u + v) - fun(z + u - v) - fun(z - u + v) + fun(z - u - v)) / 4e-8
    return d, np.array([[xx, xy], [xy, yy]])


def local19(fun, z, L, jcase):
    """Damped Newton steps on free coordinates. Skip nonsmooth starts."""
    z = np.asarray(z, dtype=float)
    mu = 1.0
    for _ in range(200):
        if jcase == 2:
            corners = np.r_[z, np.sin(z[0]), np.cos(z[1]), abs(z).sum() - 1]
            if min(abs(corners)) < 3e-4:
                break
        d, H = derivatives(fun, z)
        if max(abs(z - np.clip(z - d, -L, L))) < 1e-6:
            return z, fun(z), True
        free = ~(((z == L) & (d < 0)) | ((z == -L) & (d > 0)))
        matrix = H[np.ix_(free, free)] + mu * np.eye(free.sum())
        try:
            np.linalg.cholesky(matrix)
        except np.linalg.LinAlgError:
            mu *= 4
            continue
        step = np.zeros(2)
        step[free] = np.linalg.solve(matrix, -d[free])
        p = np.clip(z + step, -L, L)
        if fun(p) >= fun(z):
            mu *= 4
        else:
            z, mu = p, mu / 2
    return z, np.inf, False
