"""Run the signals and Monte Carlo checks from any directory."""

import sys
from pathlib import Path
import numpy as np


def main():
    root = Path(__file__).resolve().parent
    for n in (26, 27, 29, 30, 31):
        sys.path.insert(0, str(root / f"ch{n}_python"))
    from acquire26 import acquire26
    from recover27 import recover27
    from coverage27 import coverage27
    from sample29 import sample29
    from ensemble30 import ensemble30
    from kinetics31 import kinetics31
    from infer31 import infer31

    a = acquire26(False)
    assert abs(a.bandwidth - 6.25032) < 0.0001
    r = recover27(False)
    assert abs(r.se - 0.044721) < 0.0001
    d = coverage27(10000, False)
    assert np.all(abs(d.tab[:, 3] - [0.95, 0.51, 0.95]) < 0.035)
    s = sample29(False)
    assert s.err[3] < s.err[0]
    e = ensemble30(False)
    assert abs(e.right - 0.5) < 0.12
    k = kinetics31(False)
    assert abs(k.est[1] - 0.20) < 0.015
    f = infer31(False)
    assert np.all(np.isfinite(f.tab))
    print("Signals and Monte Carlo checks passed.")


if __name__ == "__main__":
    main()
