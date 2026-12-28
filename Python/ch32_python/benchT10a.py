"""Chemistry 114 · benchT10a · T10"""

import numpy as np
from station114 import station114


def main():
    d = station114("T10")
    print(np.sqrt(np.mean(d.v**2)), np.mean(d.v < 0))


if __name__ == "__main__":
    main()
