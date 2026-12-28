"""Chemistry 114 · benchS6b · S6"""

import numpy as np
from station114 import station114


def main():
    d = station114("S6")
    X = np.column_stack((np.ones(5), d.q[1:]))
    y = d.area.ratio
    print(np.linalg.lstsq(X, np.column_stack((y, 1.02 * y)), rcond=None)[0])


if __name__ == "__main__":
    main()
