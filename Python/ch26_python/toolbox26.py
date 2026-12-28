"""Independent library checks with SciPy and PyWavelets."""
from types import SimpleNamespace
import numpy as np
import pywt
from scipy.signal import welch
from scipy.optimize import curve_fit
from spectrum26 import spectrum26
from signal26 import signal26


def toolbox26(show=False):
    D = signal26()
    delta = []
    for x, size, overlap in [(D.u-D.u.mean(), 200, 100), (D.v, 200, 100), (D.v, 99, 50)]:
        f, P, _, _ = spectrum26(x, 100, size, size-overlap)
        fq, Q = welch(x, fs=100, window="hann", nperseg=size, noverlap=overlap, detrend=False)
        delta.append(abs(P-Q).max())
        assert abs(f-fq).max()<1e-10 and delta[-1]<1e-10
    print("Maximum PSD discrepancies", delta)

    coeff = pywt.wavedec(D.noisy, "haar", level=5)
    sigma = np.median(abs(coeff[-1]))/.674489750196082
    threshold = sigma*np.sqrt(2*np.log(D.noisy.size))
    den = [coeff[0]] + [pywt.threshold(c, threshold, "soft") for c in coeff[1:]]
    z = pywt.waverec(den, "haar")
    Z = np.column_stack([D.x, D.noisy, D.den, z])
    pulse = (D.a>=.95) & (D.a<.97)
    rmse = np.sqrt(((Z-D.x[:, None])**2).mean(axis=0))
    height = Z[pulse].mean(axis=0)-1
    print("RMSE and pulse height for truth, noisy data, known and estimated SD", rmse, height)
    assert np.isfinite(z).all() and rmse[3] < rmse[1]

    def model(t, A, b, C):
        return A*np.exp(-t/b)+C
    p, _ = curve_fit(model, D.time, D.fid.real, [4.5, .012, 0],
                     bounds=([-np.inf, .001, -np.inf], [np.inf, .05, np.inf]),
                     ftol=1e-12, xtol=1e-12)
    fitted = model(D.time, *p)
    chi = np.sum(((D.fid.real-fitted)/.11)**2)
    print("A (mV), b (ms), C (mV), chi-square", p[0], 1000*p[1], p[2], chi)
    assert abs(p-D.p).max() < 1e-5 and abs(fitted-D.fit).max()<1e-5
    assert abs(chi-np.sum(((D.fid.real-D.fit)/.11)**2)) < 1e-6 and D.time.size-p.size == 204
    if show:
        import matplotlib.pyplot as plt
        plt.plot(D.time, D.fid.real, '.', D.time, fitted)
        plt.xlabel("Time (s)")
        plt.ylabel("FID (mV)")
        plt.show()
    return SimpleNamespace(psdGap=delta[:2], wave=z, rmse=rmse, height=height, p=p, chi=chi, fitted=fitted)


if __name__ == "__main__":
    toolbox26(True)
