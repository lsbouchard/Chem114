"""One-sided Welch average and individual periodic-Hann window spectra."""
import numpy as np


def spectrum26(x, fs, M, hop):
    x = np.asarray(x)
    assert x.ndim == 1 and np.isrealobj(x) and np.isfinite(x).all() and fs > 0
    assert 4 <= M <= len(x) and hop >= 1
    w = .5-.5*np.cos(2*np.pi*np.arange(M)/M)
    blocks = np.lib.stride_tricks.sliding_window_view(x, M)[::hop]
    windowed = blocks*w
    S = abs(np.fft.rfft(windowed, axis=1)).T**2/(fs*(w @ w))
    S[1:(M+1)//2] *= 2
    T = (np.arange(len(blocks))*hop+(M-1)/2)/fs
    power = (windowed**2).sum(axis=1)/(w @ w)
    np.testing.assert_allclose(S.sum(axis=0)*fs/M, power, rtol=1e-10, atol=1e-12)
    return np.fft.rfftfreq(M, 1/fs), S.mean(axis=1), T, S
