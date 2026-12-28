"""Chemistry 114 · zerosT9 · T9"""

import numpy as np
from station114 import station114


def main():
    d = station114("T9")
    span = 2.87 - 1.01
    reference = 0.0629 * span
    diff = np.diff(d.zero)[0]
    print(d.zero, diff, reference, abs(diff) / span)
    assert abs(diff) > reference
    x, y = d.points.T
    b, C = np.polyfit(x, y, 1, cov=True)
    print(b[::-1], np.sqrt(C[0, 0]))
    assert abs(b[0] - 1.1529) < 0.001


if __name__ == "__main__":
    main()
