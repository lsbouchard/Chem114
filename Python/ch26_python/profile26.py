"""At fixed lifetime, estimate amplitude and offset by weighted regression."""
import numpy as np


def profile26(b, t, y, s):
    assert b > 0 and t.ndim == 1 and t.shape == y.shape == s.shape and np.all(s > 0)
    D = np.column_stack([np.exp(-t/b), np.ones(t.size)])/s[:, None]
    ac, _, rank, _ = np.linalg.lstsq(D, y/s, rcond=None)
    assert rank == 2
    return np.linalg.norm(y/s-D @ ac)**2, np.array([ac[0], b, ac[1]])
