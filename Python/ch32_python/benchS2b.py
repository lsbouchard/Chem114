"""Chemistry 114 · benchS2b · S2"""

from station114 import station114


def main():
    d = station114("S2")
    print(d.quad.sse, d.cubic.sse, d.F, d.p)


if __name__ == "__main__":
    main()
