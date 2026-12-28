"""Subtract a local linear background on each sweep."""

from types import SimpleNamespace as Result
import numpy as np


def cvpeaks(E, I, polarity, region, cBase, aBase):
    k = np.argmin(E)
    if not 0 < k < len(E) - 1:
        raise ValueError("Use a full high-low-high cycle")

    def peak(branch, base, sign):
        x = E[branch]
        y = I[branch] * polarity * 1e6
        bg = (x >= base[0]) & (x <= base[1])
        line = np.polyfit(x[bg], y[bg], 1)
        idx = np.where((x >= region[0]) & (x <= region[1]))[0]
        h = sign * (y[idx] - np.polyval(line, x[idx]))
        return x[idx[np.argmax(h)]], h.max(), line

    c, pc, bc = peak(slice(None, k + 1), cBase, 1)
    a, pa, ba = peak(slice(k, None), aBase, -1)
    return Result(
        Epc_V=c,
        Pc_uA=pc,
        cLine=bc,
        Epa_V=a,
        Pa_uA=pa,
        aLine=ba,
        split_mV=1000 * (a - c),
        mid_V=(a + c) / 2,
        ratio=pa / pc,
    )
