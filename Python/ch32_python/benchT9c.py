"""Chemistry 114 · benchT9c · T9"""

import numpy as np
from station114 import station114


def main():
    d = station114("T9")
    x = np.array([1, 2, 3, 3, 2, 1]) - 2
    t = np.arange(1, 7) - 3.5
    print(x @ t, x @ (t * t), abs(np.diff(d.zero)))


if __name__ == "__main__":
    main()
