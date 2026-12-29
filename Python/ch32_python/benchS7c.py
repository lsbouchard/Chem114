import numpy as np
from station114 import station114


def main():
    d = station114("S7")
    k, s = 1/d.tau, d.u/d.tau**2
    u = np.sqrt(s@s - 2*d.corr*np.prod(s))
    print(k[0]-k[1], u)


if __name__ == "__main__":
    main()
