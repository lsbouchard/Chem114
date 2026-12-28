"""Compare errors in MHz on three independent test sets."""

from diamond114 import diamond114


def main():
    print("RMSE of network and grid, by test set (MHz)")
    print(diamond114()[:, :2])


if __name__ == "__main__":
    main()
