"""Chemistry 114 · benchS2c · S2"""

import numpy as np
from station114 import station114


def main():
    d = station114("S2")
    w = np.array([0, 1, 0.5, 0])
    print(np.sqrt(w @ d.cubic.C @ w) / (2 * d.cubic.B))


if __name__ == "__main__":
    main()
