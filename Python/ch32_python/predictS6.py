"""Chemistry 114 · predictS6 · S6"""

import numpy as np
from station114 import station114


def main():
    d = station114("S6")
    S = d.spectra
    X = S[(S[:, 0] >= 425) & (S[:, 0] <= 525), 1:].T
    q = np.repeat(d.q, 5)
    pred = np.empty_like(q)
    # Leave all five scans of the same preparation out together.
    for i in range(6):
        test = np.arange(30) // 5 == i
        mu = X[~test].mean(axis=0)
        A = X[~test] - mu
        y = q[~test] - q[~test].mean()
        reg = 0.001 * np.sum(A * A)
        w = A.T @ np.linalg.solve(A @ A.T + reg * np.eye(len(y)), y)
        pred[test] = q[~test].mean() + (X[test] - mu) @ w
    print(np.column_stack((d.q, pred.reshape(6, 5).mean(axis=1))))


if __name__ == "__main__":
    main()
