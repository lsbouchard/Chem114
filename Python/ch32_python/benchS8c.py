"""Chemistry 114 · benchS8c · S8"""

import numpy as np
from station114 import station114


def main():
    d = station114("S8")
    c = np.sort(d.B.center)
    print((c[:2] + c[::-1][:2]) / 2)
    print(1000 * d.line.slope, 0.10 / d.line.slope)


if __name__ == "__main__":
    main()
