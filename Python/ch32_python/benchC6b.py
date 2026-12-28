"""Chemistry 114 · benchC6b · C6"""

from station114 import station114


def main():
    d = station114("C6")
    print(100 * (d.naive / d.k - 1))


if __name__ == "__main__":
    main()
