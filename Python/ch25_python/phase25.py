"""Voltage channels and rotational invariance. Run with --models for
additional scikit-learn regressors and margin-based SVM classification.
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial.distance import cdist


def rotate(X):
    return np.c_[-X[:, 1], X[:, 0]]


def radius(X):
    return np.hypot(*X.T)[:, None]


def simulate():
    rng = np.random.default_rng(114)
    y = rng.uniform(0.2, 2, 200)
    phi = rng.uniform(-0.25, 0.25, 200)
    X = y[:, None] * np.c_[np.cos(phi), np.sin(phi)] + 0.03 * rng.normal(size=(200, 2))
    T = X[120:]
    return X[:120], y[:120], np.vstack([T, rotate(T)]), np.tile(y[120:], 2)


def paired_rmse(target, P):
    return np.sqrt(np.mean((target[:, None] - P).reshape(2, 80, -1) ** 2, axis=1))


def extra_models(A, b, Z, target):
    from sklearn.ensemble import BaggingRegressor
    from sklearn.gaussian_process import GaussianProcessRegressor
    from sklearn.gaussian_process.kernels import RBF, WhiteKernel
    from sklearn.metrics import confusion_matrix, roc_auc_score
    from sklearn.neural_network import MLPRegressor
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    trees = BaggingRegressor(n_estimators=150, random_state=114)
    gp = GaussianProcessRegressor(kernel=RBF() + WhiteKernel(), normalize_y=True)
    net = make_pipeline(
        StandardScaler(),
        MLPRegressor(
            hidden_layer_sizes=(12, 6), solver="lbfgs", max_iter=2500, random_state=114
        ),
    )
    P = np.column_stack([model.fit(A, b).predict(Z) for model in (trees, gp, net)])
    print(
        "Largest paired changes, bagging, GP and network",
        np.max(abs(P[:80] - P[80:]), axis=0),
    )
    B = Z
    avg = np.zeros(len(Z))
    for _ in range(4):
        avg += trees.predict(B) / 4
        B = rotate(B)
    gap = max(abs(avg[:80] - avg[80:]))
    print(
        "Four-view trees, paired change and RMSE",
        gap,
        np.sqrt(np.mean((avg - target) ** 2)),
    )
    assert gap < 1e-10
    for name, model, X, T in [
        ("Raw", SVC(kernel="rbf", gamma=1 / (2 * 0.30**2)), A, Z),
        ("Magnitude", SVC(kernel="linear"), radius(A), radius(Z)),
    ]:
        model.fit(X, b >= 1.10)
        for j, v in enumerate(np.split(np.arange(160), 2), 1):
            truth = target[v] >= 1.10
            score = model.decision_function(T[v])
            print(name, j, "AUC", roc_auc_score(truth, score))
            print(confusion_matrix(truth, model.predict(T[v]), labels=[False, True]))
    return P


def phase25(models=False):
    A, b, Z, target = simulate()

    def line(X):
        return np.c_[np.ones(len(X)), X]

    def linear(X, T):
        return line(T) @ np.linalg.lstsq(line(X), b, rcond=None)[0]

    idx = cdist(Z, A).argsort(1)[:, :5]
    P = np.c_[linear(A, Z), b[idx].mean(1), linear(radius(A), radius(Z))]
    names = ["Linear", "5-NN", "Magnitude"]
    assert max(abs(P[:80, 2] - P[80:, 2])) < 1e-12
    if models:
        P = np.c_[P, extra_models(A, b, Z, target)]
        names += ["Bag", "GP", "Network"]
    rmse = paired_rmse(target, P)
    print("Original and rotated RMSE (mM)", names, rmse, sep="\n")
    _, (ax, bx) = plt.subplots(1, 2, figsize=(10, 5), layout="constrained")
    ax.plot(*Z[:80].T, "o", *Z[80:].T, ".")
    ax.axis("equal")
    ax.set(xlabel="I (mV)", ylabel="Q (mV)")
    ax.legend(["Original", "Rotated"])
    ix = np.arange(len(names))
    for j, label in enumerate(["Original", "Rotated"]):
        bx.bar(ix + 0.36 * (j - 0.5), rmse[j], 0.36, label=label)
    bx.set_xticks(ix, names, rotation=25)
    bx.set_ylabel("RMSE (mM)")
    bx.legend()
    return dict(train=A, response=b, test=Z, target=target, pred=P, rmse=rmse)


if __name__ == "__main__":
    import sys

    phase25("--models" in sys.argv)
    plt.show()
