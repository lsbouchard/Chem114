"""Shuffled-label control and learning curves on development vials."""

import matplotlib.pyplot as plt
import numpy as np
from ridge21 import ridge21
from spectra21 import nearest, spectra21


def controls21():
    X, y, wl, S, g, _ = spectra21()
    X, y = X[:60], y[:60]
    g, S = g[:180], S[:180]
    near = nearest(S, g)
    assert np.all(near[:, 0] == g) and np.all(near[:, 1] != g)
    rng = np.random.default_rng(114)
    errors = np.empty((501, 2))
    for i in range(501):
        z = rng.permutation(y) if i else y
        errors[i] = np.sqrt(np.mean((z[near] - z[g, None]) ** 2, axis=0))
    print(
        "Scan and vial RMSE, shuffled RMS (mM)",
        errors[0],
        np.sqrt(np.mean(errors[1:] ** 2, axis=0)),
    )
    print("Exact shuffled RMS", np.sqrt(2) * y.std(ddof=1))
    n = np.arange(8, 49, 8)
    loss = np.zeros((len(n), 3))
    one = np.c_[np.ones(60), X[:, wl == 466]]
    rng = np.random.default_rng(115)
    for _ in range(20):
        perm = rng.permutation(60)
        for v in np.split(perm, 5):
            pool = perm[~np.isin(perm, v)]
            for h, count in enumerate(n):
                u = pool[:count]
                p = ridge21(X[u], y[u], X, 1e-4)[0]
                a = np.linalg.lstsq(one[u], y[u], rcond=None)[0]
                loss[h] += [
                    np.mean((p[u] - y[u]) ** 2),
                    np.mean((p[v] - y[v]) ** 2),
                    np.mean((one[v] @ a - y[v]) ** 2),
                ]
    curve = np.sqrt(loss / 100)
    print("n, ridge train, ridge validation, 466 nm validation", np.c_[n, curve])
    _, (ax, bx) = plt.subplots(1, 2, layout="constrained")
    ax.hist(errors[1:, 1], bins=18)
    ax.axvline(errors[0, 1], color="black")
    ax.set(xlabel="Vial-split RMSE (mM)", ylabel="Shuffles")
    bx.plot(n, curve, "o-")
    bx.legend(["Ridge train", "Ridge validation", "466 nm validation"])
    bx.set(xlabel="Training vials", ylabel="RMSE (mM)")
    return dict(errors=errors, sizes=n, curve=curve, labels=y, near=near, group=g)


if __name__ == "__main__":
    controls21()
    plt.show()
