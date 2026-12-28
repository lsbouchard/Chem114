"""Chemistry 114 · benchT9a · T9"""

import numpy as np
from station114 import station114


def main():
    d = station114("T9")
    print(d.zero, np.diff(d.zero), 0.0629 * (2.87 - 1.01))


if __name__ == "__main__":
    main()
