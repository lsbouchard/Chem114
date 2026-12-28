"""Chemistry 114 · intervalC4 · C4"""

from station114 import station114


def main():
    d = station114("C4")
    from data.C4.c4uncert import c4uncert

    out = c4uncert(
        d.P,
        d.fits,
        [174, -3],
        [0.02, 0.4],
        7.4e-7,
        50,
        [0.15, 0.15, 0.003, 0.004, 0.015],
        5000,
    )
    print(out.pct, out.invalid)
    assert out.pct[0, 2] < 48 < out.pct[2, 2]


if __name__ == "__main__":
    main()
