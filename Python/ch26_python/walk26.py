"""Free and reflected random walks with exact endpoint distributions."""
from types import SimpleNamespace
import numpy as np
from scipy.stats import binom


def walk26():
    rng = np.random.default_rng(114)
    x, y = rng.normal(size=(2, 100000))
    R, shifted = np.hypot(x, y), np.hypot(x+2, y)
    print(R.mean(), (R**2).mean(), (shifted**2).mean())
    N, a, n = 64, 4, 50000
    free = np.zeros(n, dtype=int)
    wall = free.copy()
    for _ in range(N):
        step = 2*(rng.random(n)<.5)-1
        free += step
        wall = a-abs(a-wall-step)
    k = np.arange(-N, N+1, 2)
    p = binom.pmf((N+k)//2, N, .5)
    def mass(position, weights=None):
        return np.bincount((position+N)//2, weights=weights, minlength=k.size)
    q = mass(a-abs(a-k), p)
    ph, qh = mass(free)/n, mass(wall)/n
    assert abs(q.sum()-1)<1e-11 and wall.max() <= a and abs(q-qh).max()<.01
    print("Reflected mean, variance and simulation", k @ q, k**2 @ q-(k @ q)**2,
          wall.mean(), wall.var(ddof=1))
    return SimpleNamespace(R=R, shifted=shifted, k=k, p=p, q=q, ph=ph, qh=qh)


if __name__ == "__main__":
    walk26()
