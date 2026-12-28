"""Chemistry 114 · benchT9b · T9"""

import numpy as np
from station114 import station114


def main():
    d = station114("T9")
    x, y = d.points.T
    b = np.polyfit(x, y, 1)
    print(b[::-1], np.linalg.norm(y - np.polyval(b, x)) / np.sqrt(6))


if __name__ == "__main__":
    main()
