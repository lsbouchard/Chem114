"""Solvent comparisons with unequal group sizes and a common control."""

from posthoc13 import comparisons


def main():
    groups = [[97, 99, 100, 100, 101, 103],
              [101.3, 102.3, 104.3, 105.3], [104, 106, 108]]
    comparisons(groups, ["1", "2", "3"])


if __name__ == "__main__":
    main()
