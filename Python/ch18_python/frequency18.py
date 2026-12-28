"""Profile sinusoid frequency in kHz using times in ms and voltages in mV."""

import numpy as np
from scipy.optimize import minimize_scalar


def frequency18(t, y):
    t, y = np.ravel(t), np.ravel(y)

    def Q(v):
        angle = 2 * np.pi * v * t
        X = np.c_[np.ones_like(t), np.cos(angle), np.sin(angle)]
        beta = np.linalg.lstsq(X, y, rcond=None)[0]
        return np.sum(((y - X @ beta) / 0.05) ** 2)

    candidates = []
    for left in (0.05, 0.55):
        v = left + np.arange(401) * 0.001
        q = np.array([Q(x) for x in v])
        idx = np.where((q[1:-1] < q[:-2]) & (q[1:-1] <= q[2:]))[0] + 1
        candidates.extend([(v[0], q[0]), (v[-1], q[-1])])
        for j in idx:
            r = minimize_scalar(
                Q,
                bounds=(v[j - 1], v[j + 1]),
                method="bounded",
                options={"xatol": 1e-11},
            )
            candidates.append((r.x, r.fun))
    return np.array(sorted(candidates, key=lambda item: item[1])), Q
