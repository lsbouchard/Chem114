"""Chemistry 114 · benchS4a · S4"""

import numpy as np
from station114 import station114


def main():
    d = station114("S4")
    h = np.arange(1, 90)
    print(90 / (1 + 2 * np.sum((1 - h / 90) * 0.8**h)))


if __name__ == "__main__":
    main()
