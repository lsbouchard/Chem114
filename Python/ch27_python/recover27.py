"""Recover an optical modulation and two overlapping spectral peaks."""
from types import SimpleNamespace
import numpy as np
from scipy.stats import norm


def recover27(show=True):
    rng = np.random.default_rng(126)
    fs = 500
    t = np.arange(1000)/fs
    c, s = np.cos(2*np.pi*37*t), np.sin(2*np.pi*37*t)
    X = np.column_stack([np.ones(t.size), t, np.sin(2*np.pi*60*t), np.cos(2*np.pi*60*t)])
    h = c-X @ np.linalg.lstsq(X, c, rcond=None)[0]
    h /= np.linalg.norm(h)
    base = 3+.8*t+2*X[:, 2]
    A, sigma = .12, 1.
    y = base+A*c+sigma*rng.normal(size=t.size)
    estimate, se = (h @ y)/(h @ c), sigma/(h @ c)
    uv = np.linalg.lstsq(np.column_stack([X, c, s]), y, rcond=None)[0]
    one = np.linalg.lstsq(np.column_stack([X, c]), y, rcond=None)[0]
    assert abs(one[-1]-estimate) < 1e-10

    score = np.empty((5000, 2))
    cut = norm.isf(.01)
    for j in range(0, 5000, 100):
        noise = sigma*rng.normal(size=(t.size, 100))
        q = h @ (base[:, None]+noise)/sigma
        score[j:j+100] = np.column_stack([q, q+A/se])
    rates = (score>cut).mean(axis=0)
    predicted = norm.sf([cut, cut-A/se])
    print("Detection rates and theory", rates, predicted)
    assert abs(rates-predicted).max()<.035

    # Fit a quadratic locally. Its constant and linear terms estimate level and slope.
    j = np.arange(-4, 5)
    V = np.column_stack([np.ones(9), j, j**2])
    G = np.linalg.pinv(V)
    smooth, deriv = G[0], fs*G[1]
    assert np.linalg.norm(G @ V-np.eye(3))<1e-12
    p = np.exp(-.5*(np.arange(-40, 41)/2)**2)
    sg = np.convolve(p, smooth[::-1], "same")
    box = np.convolve(p, np.ones(9)/9, "same")

    n = 128
    u = np.arange(n)
    kernel = np.exp(-np.minimum(u, n-u)**2/18)
    H = np.fft.fft(kernel/kernel.sum())
    truth = np.exp(-.5*((u-55)/2)**2)+.65*np.exp(-.5*((u-64)/2)**2)
    obs = np.fft.ifft(H*np.fft.fft(truth)).real+.012*rng.normal(size=n)
    rec = np.column_stack([np.fft.ifft(H.conj()*np.fft.fft(obs)/(abs(H)**2+lam)).real
                           for lam in [1e-7, .003, .2]])
    err = np.sqrt(((rec-truth[:, None])**2).mean(axis=0))
    print("Estimate and SE (mV)", estimate, se, "peak heights", sg[40], box[40])
    assert err[1]<err[0] and sg[40]>box[40]
    if show:
        import matplotlib.pyplot as plt
        fig, (a, b) = plt.subplots(2, 1, layout="constrained")
        a.plot(t, y)
        a.set(xlabel="Time (s)", ylabel="Voltage (mV)")
        b.plot(u, np.column_stack([obs, truth, rec[:, 1]]))
        b.set(xlabel="Channel", ylabel="Absorbance")
        b.legend(["Observed", "Truth", "Recovered"])
        plt.show()
    return SimpleNamespace(t=t, y=y, score=score, cut=cut, rates=rates, theory=predicted,
                           se=se, est=estimate, amp=np.hypot(*uv[-2:]), pulse=np.column_stack([p, sg, box]),
                           obs=obs, truth=truth, rec=rec, err=err, deriv=deriv)


if __name__ == "__main__":
    recover27()
