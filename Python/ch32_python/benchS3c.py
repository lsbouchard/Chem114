"""Chemistry 114 · benchS3c · S3"""

import numpy as np
from station114 import station114


def main():
    d = station114("S3")
    D, I = d.P[:, :2].T
    b = D + I + 1 / d.fit[2]
    x = 2 * D * I / (b + np.sqrt(b * b - 4 * D * I))
    print(max(0, (x @ d.s) / (x @ x)))


if __name__ == "__main__":
    main()
