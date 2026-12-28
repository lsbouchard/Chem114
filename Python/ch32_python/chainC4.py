"""Chemistry 114 · chainC4 · C4"""

import numpy as np
from station114 import station114


def main():
    d = station114("C4")
    print([[d.r.kf, d.r.kb, d.r.Kd], [*d.joint, d.joint[0] / d.joint[1]]])
    print(np.column_stack((1000 * d.r.x, d.r.rate, d.r.residual)))
    assert abs(d.r.Kd - 47.97) < 0.02 and abs(d.joint[0] - 2.932) < 0.01


if __name__ == "__main__":
    main()
