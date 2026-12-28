"""Chemistry 114 · benchC4c · C4"""

from station114 import station114


def main():
    d = station114("C4")
    print(d.r.kf, d.r.kb, d.r.Kd)
    print(d.sensitivity)


if __name__ == "__main__":
    main()
