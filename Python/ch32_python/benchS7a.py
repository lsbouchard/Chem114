import numpy as np
from station114 import station114


def main():
    d = station114("S7")
    A = -np.log10(d.R)
    u = d.rel * np.sqrt(2*(1-d.rho)) / np.log(10)
    print(A, u)


if __name__ == "__main__":
    main()
