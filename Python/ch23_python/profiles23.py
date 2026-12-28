"""Dictionary learning on synthetic signals. Run with --maps for t-SNE
and UMAP (requires scikit-learn and the optional umap-learn package).
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial.distance import cdist


def neighbors(A):
    d = cdist(A, A)
    np.fill_diagonal(d, np.inf)
    return np.argsort(d, axis=1)[:, :10]


def profiles23(maps=False):
    rng = np.random.default_rng(114)
    donor = np.repeat(np.arange(8), 30)
    n = len(donor)
    batch = np.tile([1, 2], n // 2)
    t = rng.random(n)
    H0 = np.c_[(1 - t) ** 2, 2 * t * (1 - t), t**2]
    D0 = np.repeat(np.eye(3), 12, axis=0) + 0.08 * rng.random((36, 3))
    offset = 0.09 * rng.normal(size=(8, 36))
    X = (H0 @ D0.T + 0.025) * np.exp(0.13 * rng.normal(size=(n, 36)) + offset[donor])
    X[:, :6] += 0.32 * (batch[:, None] == 2)
    Y, Z = X[donor < 6], X[donor >= 6]
    D = rng.random((36, 3))
    D /= np.linalg.norm(D, axis=0)
    H = rng.random((len(Y), 3))
    # Alternate projected updates of codes and atoms.
    for _ in range(400):
        H = np.maximum(0, H - ((H @ D.T - Y) @ D + 0.025) / np.linalg.norm(D, 2) ** 2)
        D = np.maximum(0, D - (D @ H.T - Y.T) @ H / np.linalg.norm(H, 2) ** 2)
        D /= np.maximum(1, np.linalg.norm(D, axis=0))
    # Freeze the dictionary before coding the two held-out donors.
    B = np.zeros((len(Z), 3))
    for _ in range(150):
        B = np.maximum(0, B - ((B @ D.T - Z) @ D + 0.025) / np.linalg.norm(D, 2) ** 2)
    rel = np.linalg.norm(Z - B @ D.T) / np.linalg.norm(Z)
    null = np.linalg.norm(Z - Y.mean(0)) / np.linalg.norm(Z)
    print("Relative error, fixed mean and dictionary", null, rel)
    assert (np.linalg.norm(D, axis=0) <= 1 + 1e-10).all() and (B >= 0).all()
    _, (ax, bx) = plt.subplots(1, 2, layout="constrained")
    index = np.arange(1, 37)
    ax.plot(index, D)
    ax.set(xlabel="Peptide index", ylabel="Atom loading")
    bx.plot(index, Z[0], "o", index, D @ B[0], "-")
    bx.set(xlabel="Peptide index", ylabel="Intensity")
    bx.legend(["Held out", "Reconstruction"])
    # Exploratory views use all cells, independently of the validation above.
    L = np.log1p(X)
    U, s, _ = np.linalg.svd(L - L.mean(0), full_matrices=False)
    PCs = U[:, :10] * s[:10]
    views = {"PCA": PCs[:, :2]}
    if maps:
        from sklearn.manifold import TSNE

        views["t-SNE"] = TSNE(perplexity=20, random_state=114).fit_transform(PCs)
        try:
            from umap import UMAP
        except ImportError:
            print("Install umap-learn to add the optional UMAP panel.")
        else:
            views["UMAP"] = UMAP(
                n_neighbors=15, random_state=114, n_jobs=1
            ).fit_transform(PCs)
    original = neighbors(PCs)
    stats = []
    _, axes = plt.subplots(
        2, len(views), figsize=(4 * len(views), 6), squeeze=False, layout="constrained"
    )
    for j, (name, M) in enumerate(views.items()):
        J = neighbors(M)
        overlap = (J[:, :, None] == original[:, None, :]).any(axis=2).mean()
        stats.append(
            [
                overlap,
                (batch[J] == batch[:, None]).mean(),
                (donor[J] == donor[:, None]).mean(),
            ]
        )
        axes[0, j].set_title(name)
        for ax, c, label in zip(axes[:, j], (t, batch), ("Latent coordinate", "Batch")):
            ax.scatter(*M.T, c=c, s=15)
            ax.set_ylabel(label)
    print("Overlap, same batch, same donor", list(views), np.array(stats))
    return dict(
        X=X,
        D=D,
        test=Z,
        codes=B,
        t=t,
        donor=donor,
        batch=batch,
        views=views,
        metrics=np.array(stats),
        relative=[null, rel],
        PCs=PCs,
    )


if __name__ == "__main__":
    import sys

    profiles23("--maps" in sys.argv)
    plt.show()
