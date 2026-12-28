"""Three crystal forms. Compare one-vs-rest, pairwise and micro AUC."""

import numpy as np
from daycv22 import win
from sklearn.metrics import roc_auc_score

if __name__ == "__main__":
    S = (
        np.array(
            [
                [80, 15, 5],
                [65, 25, 10],
                [45, 40, 15],
                [40, 50, 10],
                [45, 20, 35],
                [20, 70, 10],
                [15, 55, 30],
                [40, 35, 25],
                [10, 25, 65],
                [35, 25, 40],
                [45, 15, 40],
            ]
        )
        / 100
    )
    y = np.repeat(np.arange(3), [5, 3, 3])
    C = np.zeros((3, 3), dtype=int)
    np.add.at(C, (y, S.argmax(1)), 1)
    n, m, t = C.sum(1), C.sum(0), C.diagonal()
    prec, rec, F = t / m, t / n, 2 * t / (n + m)
    print(C, np.c_[prec, rec, F], sep="\n")
    print(
        "Accuracy, macro recall, macro and weighted F1",
        t.sum() / n.sum(),
        rec.mean(),
        F.mean(),
        n @ F / n.sum(),
    )
    A = np.zeros(3)
    B = np.zeros((3, 3))
    for c in range(3):
        u = S[y == c, c]
        A[c] = win(u, S[y != c, c])
        for j in range(3):
            if j != c:
                B[c, j] = win(u, S[y == j, c])
        assert abs(roc_auc_score(y == c, S[:, c]) - A[c]) < 1e-12
    H = y[:, None] == np.arange(3)
    micro = win(S[H], S[~H])
    print("Class AUC", A)
    print(
        "Macro, weighted, micro, pairwise",
        A.mean(),
        n @ A / n.sum(),
        micro,
        B.sum() / 6,
    )
    assert np.isclose(A.mean(), 17 / 18) and np.isclose(B.sum() / 6, 0.95)
