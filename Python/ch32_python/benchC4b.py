"""Chemistry 114 · benchC4b · C4"""

import numpy as np
from station114 import station114


def main():
    d = station114("C4")
    print(d.f.tau, d.f.logTau)
    print(0.046 / np.array([0.20, 2]))


if __name__ == "__main__":
    main()
