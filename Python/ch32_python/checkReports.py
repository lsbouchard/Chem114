"""Check reference results on the companion data only."""

import numpy as np
from importlib import import_module
from station114 import station114


def main():
    for (
        name
    ) in "chainC4 intervalC4 scaleS8 zerosT9 predictS6 branchCV componentsS3 isotopeS2 matchT10 compareS8".split():
        print(name)
        import_module(name).main()
    assert abs(station114("C4").f.tau - 8.396) < 0.002
    d = station114("C5")
    assert abs(-8.314 * np.polyfit(1000 / d.T, np.log(d.rate), 1)[0] - 48.03) < 0.03
    d = station114("C6")
    assert abs(d.naive[2] / d.k[2] - 0.7012) < 0.0003
    d = station114("CV")
    assert abs(d.p.Pc_uA - 26.0326) < 0.001 and abs(d.g.D - 7e-6) < 1e-10
    d = station114("S2")
    assert abs(d.cubic.B - 10.59263) < 0.00001 and d.F > 3500
    assert abs(station114("S3").fit[2] - 1.3981) < 0.0001
    assert abs(station114("S4").mu - 5.903) < 0.001
    assert abs(station114("S6").area.kq / 1e9 - 9.159) < 0.002
    d = station114("S7")
    assert np.isclose(-np.log10(d.R), -.00860017)
    r = np.diff(d.y)
    assert np.isclose(-d.h / np.log(r[1]/r[0]), .72134752)
    s = d.u / d.tau**2
    assert np.isclose(s@s - 2*d.corr*np.prod(s), .0048)
    d = station114("S8")
    H = np.array([[0.5, 0.5], [-1, 1]])
    assert np.linalg.norm(d.pairCov - H @ d.centerCov @ H.T) < 1e-9
    assert np.max(abs(station114("T4").mu[:, 0] - [1.510, 2.485, 1.630])) < 0.001
    assert abs(np.diff(station114("T9").zero)[0] + 0.1548) < 0.0002
    d = station114("T10")
    D = (np.mean(d.v**2) + 2 * np.mean(d.v[1:] * d.v[:-1])) / (2 * d.dt)
    assert abs(D - d.D) < 0.012
    print("Report and station checks passed.")


if __name__ == "__main__":
    main()
