"""Chemistry 114 · benchS6c · S6"""

import numpy as np
from station114 import station114


def main():
    d = station114("S6")
    k = np.array([d.area.slope, d.other.area.slope]) / 11.6e-9
    print(k, k[0] / k[1])


if __name__ == "__main__":
    main()
