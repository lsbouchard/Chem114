"""Chemistry 114 · matchT10 · T10"""

import numpy as np
from station114 import station114


def main():
    d = station114("T10")
    from scipy.signal import correlate2d

    x, y = np.meshgrid(np.arange(-12, 13), np.arange(-12, 13))

    def spot(a, b):
        return np.exp(-((x - a) ** 2 + (y - b) ** 2) / 6)

    score = correlate2d(spot(2, 1) + 1.12 * spot(-6, 1), spot(0, 0), mode="same")
    for restricted in (False, True):
        if restricted:
            score[x * x + y * y > 16] = -np.inf
        idx = np.unravel_index(np.argmax(score), score.shape)
        print(x[idx], y[idx])


if __name__ == "__main__":
    main()
