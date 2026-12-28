"""Averaging with shared drift and one-dimensional diffusion."""

import numpy as np


def main():
    n = np.array([1, 4, 16, 64])
    sd_read, sd_drift = 2.0, 0.5
    same = np.sqrt(sd_drift**2 + sd_read**2 / n)
    fresh = np.sqrt((sd_drift**2 + sd_read**2) / n)
    print("Readings, SD with shared drift, SD with independent drift (mV)")
    print(np.column_stack((n, same, fresh)))
    assert abs(same[2] - np.sqrt(0.5)) < 1e-12 and same[3] > 0.5

    diffusivity = 0.20  # square micrometers per second
    t = np.array([0, 1, 4, 9])
    print("Time (s), RMS displacement along one axis (micrometers)")
    print(np.column_stack((t, np.sqrt(2 * diffusivity * t))))


if __name__ == "__main__":
    main()
