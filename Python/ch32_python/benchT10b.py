"""Chemistry 114 · benchT10b · T10"""

import numpy as np
from station114 import station114


def main():
    d = station114("T10")
    u = d.X[6:] - d.X[:-6]
    print(np.corrcoef(u[:-1].ravel(), u[1:].ravel()))


if __name__ == "__main__":
    main()
