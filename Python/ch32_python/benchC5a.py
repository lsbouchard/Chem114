"""Chemistry 114 · benchC5a · C5"""

from station114 import station114


def main():
    d = station114("C5")
    print(d.P[:3, 2:4], 1000 * d.v[:3])


if __name__ == "__main__":
    main()
