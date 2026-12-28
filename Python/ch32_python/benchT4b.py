"""Chemistry 114 · benchT4b · T4"""

import numpy as np
from station114 import station114


def main():
    d = station114("T4")
    x, y = d.f.x, d.f.eps
    X = np.column_stack((np.ones_like(x), x))
    print(
        np.linalg.lstsq(X, np.column_stack((y, y - 1 / 64, y * 64 / 65)), rcond=None)[0]
    )


if __name__ == "__main__":
    main()
