"""Run the three numerical workshops and plot their results."""
import numpy as np
from basics26 import basics26
from signal26 import signal26
from walk26 import walk26
from plots26 import plots26


def lab26(show=True):
    C, D, F = basics26(), signal26(), walk26()
    assert D.fit.size == D.time.size and np.all(np.isfinite(D.fit))
    assert abs(F.p.sum()-1)<1e-8
    if show:
        plots26(C, D, F)
    print("Chapter 26 numerical checks passed.")
    return C, D, F


if __name__ == "__main__":
    lab26()
