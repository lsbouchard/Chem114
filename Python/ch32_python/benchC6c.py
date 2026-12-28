"""Chemistry 114 · benchC6c · C6"""

import numpy as np
from station114 import station114


def main():
    d = station114("C6")
    print(d.T[[2, 5]], abs(d.k[2] - d.k[5]) / np.sqrt(2))


if __name__ == "__main__":
    main()
