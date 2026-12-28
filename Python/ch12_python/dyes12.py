"""Eight dye shifts, simultaneous confidence intervals and adjusted tests."""

import numpy as np
from scipy.stats import norm

from adjust12 import adjust12


def main():
    dyes = np.array(list("ABCDEFGH"))
    shift = np.array([4.56, -7, 2, 5.40, 4, -4.60, 0.90, -3.30])
    se, alpha = 2, 0.05
    p = 2 * norm.sf(abs(shift / se))
    adjusted = adjust12(p)
    half = norm.isf(alpha / (2 * len(shift))) * se
    print("Dye, shift, lower, upper, raw p, Bonferroni, Holm, BH, BY")
    for label, row in zip(dyes, np.column_stack((shift, shift-half, shift+half, p, adjusted))):
        print(label, " ".join(f"{x:9.5f}" for x in row))
    print("Rejections", np.sum(np.column_stack((p, adjusted)) <= alpha, axis=0))
    print("BH discoveries", dyes[adjusted[:, 2] <= alpha])


if __name__ == "__main__":
    main()
