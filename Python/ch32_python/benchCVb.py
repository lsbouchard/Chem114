"""Chemistry 114 · benchCVb · CV"""

import numpy as np
from station114 import station114


def main():
    d = station114("CV")
    x = np.sqrt(d.rate[:, 0] / 1000)
    b = np.polyfit(x, d.rate[:, 1:3], 1)
    print((b[0, 1] / b[0, 0]) ** 2)


if __name__ == "__main__":
    main()
