"""Chemistry 114 · benchC5c · C5"""

import numpy as np
from station114 import station114


def main():
    d = station114("C5")
    for h in (0, 2):
        x = 1000 / (d.T + [h, 0, 0])
        print(-8.314 * np.polyfit(x, np.log(d.rate), 1)[0])


if __name__ == "__main__":
    main()
