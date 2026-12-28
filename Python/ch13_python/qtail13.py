"""Survival function of the studentized range."""

from scipy.stats import studentized_range


def qtail13(q, g, nu):
    """SciPy evaluates the studentized-range integral numerically."""
    return studentized_range.sf(q, g, nu)


def main():
    print("Right tail for three groups and six residual degrees of freedom")
    print(qtail13(4.3392, 3, 6))


if __name__ == "__main__":
    main()
