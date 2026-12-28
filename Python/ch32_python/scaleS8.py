"""Chemistry 114 · scaleS8 · S8"""

import numpy as np
from station114 import station114


def main():
    d = station114("S8")
    beta = 1000 * d.line.slope
    delta = 2571 * d.line.se
    print(beta, beta - delta, beta + delta)
    print(np.column_stack((d.pair, d.se)), np.column_stack((d.B.center, d.B.width)))
    assert abs(beta + 74.43) < 0.03 and np.all(d.se > 0) and not d.flag


if __name__ == "__main__":
    main()
