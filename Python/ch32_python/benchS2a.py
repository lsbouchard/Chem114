"""Chemistry 114 · benchS2a · S2"""

import numpy as np
from station114 import station114


def main():
    d = station114("S2")
    w = d.h[[1773, 1782], 0]
    print(np.diff(w), np.diff(w) / 9)


if __name__ == "__main__":
    main()
