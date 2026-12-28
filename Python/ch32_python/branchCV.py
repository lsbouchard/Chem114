"""Chemistry 114 · branchCV · CV"""

import numpy as np
from station114 import station114


def main():
    d = station114("CV")
    k = np.argmin(d.E)
    v = np.rint(100 * d.E)
    a, b = np.unique(v[: k + 1]), np.unique(v[k + 1 :])
    shared = np.intersect1d(a, b)
    print(len(a), len(b), len(shared))
    truth = np.repeat([1, 0], len(shared))
    guess = np.tile(shared > np.median(shared), 2)
    print(np.mean(truth == guess))


if __name__ == "__main__":
    main()
