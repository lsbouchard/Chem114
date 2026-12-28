import numpy as np


def ridge21(X, y, Z, penalty):
    """Center inside the training set and minimize SSE + penalty times squared norm."""
    mx, my = X.mean(0), y.mean()
    p = X.shape[1]
    A = np.vstack([X - mx, np.sqrt(penalty) * np.eye(p)])
    b = np.linalg.lstsq(A, np.r_[y - my, np.zeros(p)], rcond=None)[0]
    b0 = my - mx @ b
    return b0 + Z @ b, b, b0
