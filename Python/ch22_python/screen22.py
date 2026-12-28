"""ROC and precision-recall analysis with tied scores."""

import matplotlib.pyplot as plt
import numpy as np
from daycv22 import win
from scipy.integrate import trapezoid

if __name__ == "__main__":
    s = np.array([0.95, 0.85, 0.80, 0.80, 0.60, 0.55, 0.40, 0.35, 0.20, 0.10])
    y = np.array([1, 0, 1, 0, 1, 0, 0, 1, 0, 0])
    cut = np.unique(s)[::-1]
    M = s[:, None] >= cut
    tp, fp = y @ M, (1 - y) @ M
    rec, prec = tp / y.sum(), tp / (tp + fp)
    fpr, f1 = fp / (1 - y).sum(), 2 * tp / (y.sum() + tp + fp)
    auc = trapezoid(np.r_[0, rec], np.r_[0, fpr])
    ap = np.diff(np.r_[0, rec]) @ prec
    pr_trap = trapezoid(np.r_[1, prec], np.r_[0, rec])
    assert abs(auc - win(s[y == 1], s[y == 0])) < 1e-12

    def gain(x):
        return (x - y.mean()) / ((1 - y.mean()) * x)

    print(np.c_[cut, tp, fp, rec, prec, f1, gain(rec), gain(prec)])
    print(
        "AUROC, AP, PR trapezoid, Brier, log loss",
        auc,
        ap,
        pr_trap,
        np.mean((s - y) ** 2),
        -np.mean(y * np.log(s) + (1 - y) * np.log1p(-s)),
    )
    _, (a, b) = plt.subplots(1, 2, layout="constrained")
    a.plot(np.r_[0, fpr], np.r_[0, rec], "o-")
    a.set(xlabel="FPR", ylabel="TPR")
    b.step(np.r_[0, rec], np.r_[prec, prec[-1]], where="post")
    b.set(xlabel="Recall", ylabel="Precision")
    plt.show()
