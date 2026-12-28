"""Chemistry 114 · benchCVa · CV"""

from station114 import station114


def main():
    d = station114("CV")
    print(d.p.Epc_V, d.p.Pc_uA, (32.9 / d.p.Pc_uA) ** 2)


if __name__ == "__main__":
    main()
