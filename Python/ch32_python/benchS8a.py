"""Chemistry 114 · benchS8a · S8"""

import numpy as np
from station114 import station114


def main():
    d = station114("S8")
    H = np.array([[0.5, 0.5], [-1, 1]])
    print(1000 * np.sqrt(np.diag(H @ d.centerCov @ H.T)))


if __name__ == "__main__":
    main()
