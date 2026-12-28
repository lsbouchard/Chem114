"""Acquisition, Allan deviation, spectral leakage and bandwidth."""
from types import SimpleNamespace
import numpy as np
from scipy.signal import lfilter


def acquire26(show=True):
    rng = np.random.default_rng(125)
    fs, n = 100, 2**17
    t = np.arange(n) / fs
    x = 2*rng.normal(size=n) + np.cumsum(.02*rng.normal(size=n))
    m = 2**np.arange(12)
    av = np.empty(len(m))
    for j, size in enumerate(m):
        means = x.reshape(-1, size).mean(axis=1)
        av[j] = np.mean(np.diff(means)**2)/2
    model = 4/m + .02**2*(2*m**2+1)/(6*m)
    k = av.argmin()
    print("Best block time (s), Allan deviation (mV)", m[k]/fs, np.sqrt(av[k]))
    assert np.all(abs(av[:6]/model[:6]-1) < .15)

    # Normalize each taper by its coherent gain. Keep DC and Nyquist single.
    i = np.arange(256)
    y = np.cos(2*np.pi*12.66*i/fs)
    w = np.column_stack([np.ones(256), .5-.5*np.cos(2*np.pi*i/256)])
    hz = np.fft.rfftfreq(4096, 1/fs)
    amp = abs(np.fft.rfft(y[:, None]*w, 4096, axis=0))/w.sum(axis=0)
    amp[1:-1] *= 2
    assert np.all(abs(hz[amp.argmax(axis=0)]-12.66) < .04)

    a = np.exp(-2*np.pi*4/fs)
    low = lfilter([1-a], [1, -a], rng.normal(size=n))
    bandwidth = fs/2*(1-a)/(1+a)
    assert abs(low[200:].var(ddof=1)-2*bandwidth/fs) < .006
    if show:
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(2, 1, layout="constrained")
        axes[0].loglog(m/fs, np.sqrt(av), 'o', m/fs, np.sqrt(model))
        axes[0].set(xlabel="Block time (s)", ylabel="Allan deviation (mV)")
        axes[1].plot(hz, 20*np.log10(np.maximum(amp, 1e-6)))
        axes[1].set(xlim=(8, 18), ylim=(-85, 2), xlabel="Frequency (Hz)", ylabel="Amplitude (dB)")
        axes[1].legend(["Rectangular", "Hann"])
        plt.show()
    return SimpleNamespace(t=t, x=x, tau=m/fs, adev=np.sqrt(av), model=np.sqrt(model),
                           f=np.fft.rfftfreq(256, 1/fs), hz=hz, amp=amp, bandwidth=bandwidth)


if __name__ == "__main__":
    acquire26()
