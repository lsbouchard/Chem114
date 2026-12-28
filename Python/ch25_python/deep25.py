"""Compare tanh networks trained on two voltage channels or their magnitude."""

import matplotlib.pyplot as plt
import numpy as np
from phase25 import paired_rmse, radius, simulate
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler


def deep25():
    A, b, Z, target = simulate()
    P = np.zeros((len(Z), 2))
    for j, (X, T) in enumerate([(A, Z), (radius(A), radius(Z))]):
        scale = StandardScaler().fit(X)
        net = MLPRegressor(
            hidden_layer_sizes=(12,),
            activation="tanh",
            solver="adam",
            batch_size=24,
            learning_rate_init=0.01,
            shuffle=True,
            random_state=114,
            alpha=0,
        )
        # partial_fit performs one epoch, without triggering early stopping.
        for _ in range(160):
            net.partial_fit(scale.transform(X), b)
        P[:, j] = net.predict(scale.transform(T))
    rmse = paired_rmse(target, P)
    gap = np.max(abs(P[:80] - P[80:]), axis=0)
    print("Original and rotated RMSE, channels and magnitude (mM)", rmse)
    print("Largest paired change", gap)
    assert np.isfinite(P).all() and gap[1] < 1e-5
    _, axes = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
    for j, title in enumerate(["Two channels", "Magnitude"]):
        ax = axes[j]
        ax.plot(
            target[:80],
            P[:80, j],
            "o",
            target[80:],
            P[80:, j],
            ".",
            [0, 2],
            [0, 2],
            "k--",
        )
        ax.set(title=title, xlabel="Reference (mM)", ylabel="Network (mM)")
        ax.legend(["Original", "Rotated"])
    return dict(pred=P, rmse=rmse, change=gap, target=target)


if __name__ == "__main__":
    deep25()
    plt.show()
