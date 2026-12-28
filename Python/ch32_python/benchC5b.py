"""Chemistry 114 · benchC5b · C5"""

from station114 import station114


def main():
    d = station114("C5")
    print(d.k[0], 1 / (d.P[0, 2] * d.k[0]))


if __name__ == "__main__":
    main()
