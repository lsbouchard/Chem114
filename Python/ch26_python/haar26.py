"""Orthonormal Haar transform, soft thresholding and exact synthesis."""
import numpy as np


def haar26(x, levels, sigma):
    a = np.asarray(x)
    assert a.ndim == 1 and np.isrealobj(a) and sigma >= 0
    assert levels >= 1 and len(a) % (2**levels) == 0
    threshold = sigma*np.sqrt(2*np.log(len(a)))
    detail = []
    for _ in range(levels):
        u, v = a[::2], a[1::2]
        a, h = (u+v)/np.sqrt(2), (u-v)/np.sqrt(2)
        detail.append(np.sign(h)*np.maximum(abs(h)-threshold, 0))
    for h in reversed(detail):
        a = np.column_stack([a+h, a-h]).ravel()/np.sqrt(2)
    return a, threshold
