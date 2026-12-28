"""Chemistry 114 · componentsS3 · S3"""

import numpy as np
from station114 import station114


def main():
    d = station114("S3")
    Z = d.spectra
    X = (Z[:, 9:16] - Z[:, 2:9] - Z[:, 1:2]).T
    A = X - X.mean(axis=0)
    U, s, Vt = np.linalg.svd(A, full_matrices=False)
    print(s[:3] ** 2 / (s @ s), np.linalg.norm(A - s[0] * np.outer(U[:, 0], Vt[0])))


if __name__ == "__main__":
    main()
