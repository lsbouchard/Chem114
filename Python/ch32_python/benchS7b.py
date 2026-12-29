import numpy as np
from station114 import station114


def main():
    d = station114("S7")
    r = np.diff(d.y)
    q = r[1]/r[0]
    print(-d.h/np.log(q), (d.y[1]-q*d.y[0])/(1-q))


if __name__ == "__main__":
    main()
