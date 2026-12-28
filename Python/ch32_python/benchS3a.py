"""Chemistry 114 · benchS3a · S3"""

import numpy as np
from station114 import station114


def main():
    d = station114("S3")
    V = 18e-6 * np.eye(7) + 16e-6
    print(V[0, 1] / V[0, 0])


if __name__ == "__main__":
    main()
