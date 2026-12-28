import numpy as np


def derivatives(fun, z):
    u, v = 1e-4 * np.eye(2)
    d = np.array([fun(z + a) - fun(z - a) for a in (u, v)]) / 2e-4
    xx, yy = [(fun(z + a) - 2 * fun(z) + fun(z - a)) / 1e-8 for a in (u, v)]
    xy = (fun(z + u + v) - fun(z + u - v) - fun(z - u + v) + fun(z - u - v)) / 4e-8
    return d, np.array([[xx, xy], [xy, yy]])


def local_fit(fun, z, L):
    """Damped Newton steps on free coordinates."""
    z = np.asarray(z, dtype=float)
    mu = 1.0
    history = [fun(z)]
    average = history.copy()
    for _ in range(200):
        d, H = derivatives(fun, z)
        if max(abs(z - np.clip(z - d, -L, L))) < 1e-6:
            return z, fun(z), average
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
            history.append(fun(z))
            average.append(np.mean(history[-5:]))
            if len(history) >= 6 and abs(average[-1] - average[-2]) < 1e-6:
                d, _ = derivatives(fun, z)
                if max(abs(z - np.clip(z - d, -L, L))) < 1e-5:
                    return z, fun(z), average
    raise RuntimeError("Check convergence")


if __name__ == "__main__":

    def f(z):
        x, y = z
        return x * np.sin(5 * np.sin(y)) - y * np.sin(5 * np.sin(x))

    def g(z):
        return -abs(np.sin(z[0]) * np.cos(z[1])) * np.exp(
            0.5 * abs(1 - np.sqrt(sum(abs(z))))
        )

    u, F, _ = local_fit(f, [0.3, 1.4], np.pi / 2)
    w, G, _ = local_fit(g, [1.5, 3], 10)
    print(np.sin(u), F)
    print(w, G)
