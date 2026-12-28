"""Chemistry 114 · benchS6a · S6"""

import numpy as np
from station114 import station114


def main():
    d = station114("S6")
    print(d.area.slope, d.peak.slope, np.hypot(0.02, 0.03 / np.sqrt(5)))


if __name__ == "__main__":
    main()
