"""Exact paired randomization tests, Benjamini–Hochberg and Spearman."""
from itertools import permutations, product
from types import SimpleNamespace
import numpy as np


def assay26(show=True):
    # Rows are donors. Flip all six labels together within a donor.
    d = np.array([[9,6,4,1,-2,2], [7,5,5,2,3,1], [6,8,6,-3,-1,-4], [10,7,3,4,2,-3],
                  [8,4,3,5,1,4], [5,5,4,-2,-4,3], [6,9,-1,-1,2,-2], [9,6,2,3,-2,-1]])
    n, m = d.shape
    signs = np.array(list(product([-1, 1], repeat=n)))
    p = np.mean(abs(signs @ d) >= abs(d.sum(axis=0)), axis=0)
    rank = np.arange(1, m+1)
    order = np.argsort(p)
    raw = m*p[order]/rank
    bh = np.empty(m)
    bh[order] = np.minimum(1, np.minimum.accumulate(raw[::-1])[::-1])
    effect = d.mean(axis=0)/10
    print("Mean log2 change, fold change, exact p, BH adjusted p")
    print(np.vstack([effect, 2**effect, p, bh]))

    # Center the midranks and permute only the second measurement.
    a = np.array([1, 2.5, 2.5, 4, 5])-3
    b = np.array([1, 3, 2, 5, 4])-3
    rs = (a @ b)/(np.linalg.norm(a)*np.linalg.norm(b))
    pr = np.mean(abs(np.array(list(permutations(b))) @ a) >= abs(b @ a))
    print("Spearman statistic and two-sided p", rs, pr)
    assert np.isclose(pr, 8/120) and np.all(np.diff(bh[order]) >= 0)
    if show:
        import matplotlib.pyplot as plt
        fig, (ax, bx) = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
        ax.plot(rank, d.T/10, '.', rank, effect, 'kd')
        ax.set(xlabel="Peptide", ylabel="Paired log2 change")
        bx.plot(rank, p[order], 'o', rank, .05*rank/m, '--')
        bx.set(xlabel="Rank", ylabel="Probability")
        bx.legend(["Ordered p", "BH boundary"])
        plt.show()
    return SimpleNamespace(delta=d/10, effect=effect, p=p, bh=bh, rs=rs, pr=pr)


if __name__ == "__main__":
    assay26()
