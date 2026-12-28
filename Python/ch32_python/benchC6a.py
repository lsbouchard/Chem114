"""Chemistry 114 · benchC6a · C6"""

from station114 import station114


def main():
    d = station114("C6")
    print(d.f.theta, d.f.k, d.f.naive)


if __name__ == "__main__":
    main()
