"""Compare four films using Welch ANOVA and Games–Howell intervals."""

import numpy as np
import matplotlib.pyplot as plt

from games13 import games13
from welch13 import welch13


def main():
    groups = [[98, 99, 100, 100, 101, 102, 99, 101], [95, 99, 101, 103, 105, 109],
              [96, 110, 123, 131], [98, 99, 101, 103, 104]]
    n = [len(x) for x in groups]
    y = [np.mean(x) for x in groups]
    s2 = [np.var(x, ddof=1) for x in groups]
    print("Welch F, df, p", welch13(n, y, s2))
    table = games13(n, y, s2)
    print("j, i, difference j-i, SE, df, lower, upper, adjusted p")
    print(table)

    _, ax = plt.subplots(layout="constrained")
    positions = np.arange(len(table))
    ax.errorbar(table[:, 2], positions, xerr=table[:, 6] - table[:, 2],
                fmt="o", color="teal", capsize=4)
    ax.set_yticks(positions, [f"{j:.0f} − {i:.0f}" for j, i in table[:, :2]])
    ax.invert_yaxis()
    ax.axvline(0, color="grey", ls="--")
    ax.set(xlabel="Lifetime difference (ps)", ylabel="Film pair")
    plt.show()


if __name__ == "__main__":
    main()
