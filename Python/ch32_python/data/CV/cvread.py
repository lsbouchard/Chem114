"""Read a cycle from an instrument export in acquisition order."""

import re
from pathlib import Path
import numpy as np


def cvread(file, cycle=1):
    rows = []
    k = 0
    for s in Path(file).read_bytes().replace(bytes([0]), b"").decode().splitlines():
        s = s.strip()
        if not s:
            continue
        if re.fullmatch(r"Series:\s*Cycle\s*#\d+", s, re.I):
            k += 1
            continue
        k = max(k, 1)
        if k == cycle:
            x, y = map(float, re.split(r"[\s,]+", s))
            rows.append((x, y))
    if not rows or not np.isfinite(rows).all():
        raise ValueError("No valid cycle")
    return np.array(rows).T
