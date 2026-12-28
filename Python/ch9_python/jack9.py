"""Delete-one jackknife and exhaustive bootstrap of a photon rate."""

from itertools import product

import numpy as np


def main():
    t = np.array([0.2, 0.5, 1.1, 2.0, 6.2])  # ns
    n = len(t)
    rate = 1 / t.mean()
    d = np.array([1 / np.delete(t, i).mean() for i in range(n)])
    se = np.sqrt((n-1)/n * np.sum((d - d.mean())**2))
    bias = (n-1) * (d.mean() - rate)
    pseudo = n * rate - (n-1) * d
    print("Delay, leave-one-out rate, pseudovalue")
    print(np.column_stack((t, d, pseudo)))
    print("Rate, SE, bias, corrected rate", rate, se, bias, rate - bias)
    assert abs(pseudo.std(ddof=1) / np.sqrt(n) - se) < 1e-12
    assert abs(pseudo.mean() - (rate - bias)) < 1e-12

    # Every ordered resample is equally probable.
    samples = np.array(list(product(t, repeat=n)))
    rates = 1 / samples.mean(axis=1)
    prop = t.std(ddof=1) / np.sqrt(n) / t.mean()**2
    print("Bootstrap and propagated SE", rates.std(), prop)


if __name__ == "__main__":
    main()
