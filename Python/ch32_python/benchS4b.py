"""Chemistry 114 · benchS4b · S4"""

from station114 import station114


def main():
    d = station114("S4")
    print(d.checkPercent, abs(6 - 10) * 0.10 / (10 - 2) ** 2)


if __name__ == "__main__":
    main()
