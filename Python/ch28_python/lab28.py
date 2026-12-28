"""Chapter 28 numerical experiments using NumPy's seeded random stream."""
import numpy as np
from line28 import line28
from fit28 import fit28
from zeros28 import zeros28
from explore28 import explore28
from osc28 import osc28
from plots28 import plots28


def lab28(show=True):
    A, B, E, G, H = line28(), fit28(), zeros28(), explore28(), osc28()
    assert np.all(B.se>0) and B.ci[0]<B.p[1]<B.ci[1]
    # NumPy, MATLAB and Octave produce different seeded normal draws.
    assert abs(B.q-96.34837055)<1e-5 and abs(B.p[1]-1.92687229)<1e-5
    assert abs(H.q-95.04329036)<1e-5
    assert np.all(np.diff(G.Bg)<=0)
    if show:
        plots28(A, B, E, G, H)
    print("Chapter 28 numerical checks passed.")
    return A, B, E, G, H


if __name__ == "__main__":
    lab28()
