"""Chemistry 114 · benchT4a · T4"""

import numpy as np
from station114 import station114


def main():
    d = station114("T4")
    x = d.f.x
    w = (x - x.mean()) / np.sum((x - x.mean()) ** 2)
    print(w @ d.f.eps, w @ d.f.rho)


if __name__ == "__main__":
    main()
