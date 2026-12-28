"""Chemistry 114 · benchT4c · T4"""

import numpy as np
from station114 import station114


def main():
    d = station114("T4")
    m = d.mu[:, 0]
    print(m[1:] - m[0] * np.array([np.sqrt(3), 1]))


if __name__ == "__main__":
    main()
