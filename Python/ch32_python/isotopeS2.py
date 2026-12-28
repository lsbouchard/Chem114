"""Chemistry 114 · isotopeS2 · S2"""

import numpy as np
from station114 import station114


def main():
    d = station114("S2")
    from scipy.special import expit

    u = d.h[[1773, 1782], 0]
    x = u.mean() + np.array([-0.3, 0, 0.3])
    p = expit((u[1] - u[0]) * (x - u.mean()) / 0.20**2)
    print(np.column_stack((x, p, abs(p - 0.5) < 0.45)))


if __name__ == "__main__":
    main()
