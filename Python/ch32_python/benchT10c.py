"""Chemistry 114 · benchT10c · T10"""

import numpy as np
from station114 import station114


def main():
    d = station114("T10")
    q = np.mean(d.v**2)
    z = np.mean(d.v[:-1] * d.v[1:])
    print(np.array([q, q + 2 * z]) / (2 * d.dt))


if __name__ == "__main__":
    main()
