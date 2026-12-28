"""Plan paired and independent experiments under precision and cost constraints."""

import numpy as np
from scipy.stats import binom, nct, norm, t


def t_power(df, shift, alpha=0.05):
    """Two rejection tails under the noncentral t distribution."""
    c = t.isf(alpha / 2, df)
    return nct.cdf(-c, df, shift) + nct.sf(c, df, shift)


def main():
    goal, sd, delta = 0.80, 1.0, 0.50
    critical = norm.isf(0.025)
    factor = critical + norm.ppf(goal)
    n0 = int(np.ceil((factor * sd / delta)**2))
    shift = delta * np.sqrt([n0 - 1, n0]) / sd
    print("Normal n and power at n-1, n", n0, norm.cdf(-critical-shift) + norm.cdf(shift-critical))
    print("n for 0.25 half-width", int(np.ceil((critical * sd / 0.25)**2)))
    print("Detectable change with 16 measurements", factor * sd / np.sqrt(16))

    sizes = np.arange(2, 501)
    paired = t_power(sizes - 1, delta * np.sqrt(sizes) / sd)
    n_pair = sizes[paired >= goal][0]
    print("Pairs, power at n-1 and n", n_pair, paired[n_pair-3:n_pair-1])
    gap, group_sd = 4, 8
    two = t_power(2*sizes - 2, (gap/group_sd) * np.sqrt(sizes/2))
    m = sizes[two >= goal][0]
    print("Per group, power at m-1 and m", m, two[m-3:m-1])
    assert (n_pair, m) == (34, 64)

    print("Planning SD, power at n = 34, required pairs")
    for plan in (0.8, 1.0, 1.2):
        power = t_power(sizes - 1, delta * np.sqrt(sizes) / plan)
        print(plan, power[34-2], sizes[power >= goal][0])
    total = np.arange(38, 42)
    print("Recruited, probability of keeping enough pairs")
    print(np.column_stack((total, binom.sf(n_pair - 1, total, 0.90))))

    r = np.arange(1, 116)
    n = 240 // (5 + r)
    plan = np.sqrt(0.8**2 + 0.6**2 / r)
    power = t_power(n - 1, delta * np.sqrt(n) / plan)
    j = power.argmax()
    print("Best replicates, independent batches, power", r[j], n[j], power[j])


if __name__ == "__main__":
    main()
