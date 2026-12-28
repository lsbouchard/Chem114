"""Chemistry 114 · benchCVc · CV"""

from station114 import station114


def main():
    d = station114("CV")
    print(d.g.intercept, d.g.slope, d.g.D)


if __name__ == "__main__":
    main()
