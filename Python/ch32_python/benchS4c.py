"""Chemistry 114 · benchS4c · S4"""

from station114 import station114


def main():
    d = station114("S4")
    print(1e9 * d.chiM[0], d.mu, d.spin)


if __name__ == "__main__":
    main()
