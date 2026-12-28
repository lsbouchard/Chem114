"""Chemistry 114 · benchS8b · S8"""

import numpy as np
from station114 import station114


def main():
    d = station114("S8")
    print(np.column_stack((d.center, d.width, d.depth)), 1000 * d.rms)


if __name__ == "__main__":
    main()
