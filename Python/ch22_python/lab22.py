"""Tune on 60 development vials, calibrate on 30 and test on 30."""

import matplotlib.pyplot as plt
import numpy as np
from ridge22 import ridge22
from spectra22 import nearest, spectra22


def pcr(X, y, Z, h):
    A = X - X.mean(0)
    _, s, W = np.linalg.svd(A, full_matrices=False)
    L = W[:h].T
    coef = np.linalg.lstsq(A @ L, y - y.mean(), rcond=None)[0]
    return y.mean() + (Z - X.mean(0)) @ L @ coef, s**2 / (s @ s)


def lab22():
    X, y, wl, S, g, a = spectra22()
    tr, ca, te = np.arange(60), np.arange(60, 90), np.arange(90, 120)
    lam = 10.0 ** np.arange(-6, 3)
    cv = np.empty((60, len(lam)))
    pc = np.empty((60, 12))
    for j in range(5):
        u, v = tr[tr % 5 != j], tr[tr % 5 == j]
        for i, value in enumerate(lam):
            cv[v, i] = ridge22(X[u], y[u], X[v], value)[0]
        for h in range(12):
            pc[v, h] = pcr(X[u], y[u], X[v], h + 1)[0]
    R = np.sqrt(np.mean((cv - y[tr, None]) ** 2, axis=0))
    Rp = np.sqrt(np.mean((pc - y[tr, None]) ** 2, axis=0))
    pred, b, b0 = ridge22(X[tr], y[tr], X, lam[R.argmin()])
    pred_pc, frac = pcr(X[tr], y[tr], X, Rp.argmin() + 1)
    one = np.c_[np.ones(120), X[:, wl == 466]]
    single = one @ np.linalg.lstsq(one[tr], y[tr], rcond=None)[0]
    # Split conformal calibration uses the frozen model.
    rank = int(np.ceil((len(ca) + 1) * 0.9))
    q = np.sort(np.r_[abs(y[ca] - pred[ca]), np.inf])[rank - 1]
    shift = b0 + (X[te] + 0.35 * a) @ b
    Y = y[te]
    err = (
        Y[:, None]
        - np.c_[
            np.full(len(te), y[tr].mean()), single[te], pred_pc[te], pred[te], shift
        ]
    )
    rmse = np.sqrt((err**2).mean(0))
    mae = abs(err).mean(0)
    r2 = 1 - (err**2).sum(0) / np.sum((Y - Y.mean()) ** 2)
    print("Penalty, CV RMSE", np.c_[lam, R])
    print("PC count, CV RMSE", np.c_[np.arange(1, 13), Rp])
    print(
        "Mean, 466 nm, PCR, ridge, shifted ridge. RMSE, MAE, R²", np.c_[rmse, mae, r2]
    )
    print(
        "Rank, half-width, original and shifted coverage counts",
        rank,
        q,
        (abs(err[:, 3:]) <= q).sum(0),
    )
    print(
        "First PC fractions and example values",
        frac[:5],
        Y[0],
        pred[60],
        pred[90],
        shift[0] - pred[90],
    )
    assert np.allclose(pred, X @ b + b0)
    near = nearest(S[:180], g[:180])
    print(
        "Same-vial counts, scan RMSE",
        (near == g[:180, None]).sum(0),
        np.sqrt(((y[near] - y[g[:180], None]) ** 2).mean(0)),
    )
    _, axes = plt.subplots(2, 2, figsize=(9, 6), layout="constrained")
    a, b, c, d = axes.ravel()
    a.plot(wl, X[tr].T)
    a.set(xlabel="nm", ylabel="Absorbance")
    b.semilogx(lam, R, "o-")
    b.set(xlabel="Penalty", ylabel="CV RMSE")
    c.plot(Y, pred[te], "o", [0, 2], [0, 2], "--")
    c.set(xlabel="Reference (mM)", ylabel="Ridge (mM)")
    d.plot(Y, err[:, 3:], "o")
    d.axhline(0, color="black")
    d.legend(["Matched", "Shifted"])
    d.set(xlabel="Reference (mM)", ylabel="Reference minus prediction (mM)")


if __name__ == "__main__":
    lab22()
    plt.show()
