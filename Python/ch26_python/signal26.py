"""Filter a detector trace, a chirp, an image and a simulated NMR signal."""
from types import SimpleNamespace
import numpy as np
from scipy.optimize import minimize_scalar
from haar26 import haar26
from spectrum26 import spectrum26
from profile26 import profile26


def signal26():
    rng = np.random.default_rng(114)
    fs = 100
    t = np.arange(1001)/fs
    e = rng.normal(size=t.size)
    u = 50+10*np.exp(-t/2)+e
    v = np.diff(u)
    avg = np.convolve(u, np.ones(9)/9, mode="valid")
    np.testing.assert_allclose(avg, np.lib.stride_tricks.sliding_window_view(u, 9).mean(axis=1))
    print("Raw, difference-based and true SD", u.std(ddof=1), v.std(ddof=1)/np.sqrt(2), e.std(ddof=1))
    f, P, _, _ = spectrum26(u-u.mean(), fs, 200, 100)
    _, Pv, _, _ = spectrum26(v, fs, 200, 100)
    spectrum26(e, fs, 99, 49)

    a = np.arange(1024)/512
    sweep = np.cos(2*np.pi*(15*a+30*a**2))+.2*rng.normal(size=a.size)
    f1, _, t1, S1 = spectrum26(sweep, 512, 64, 4)
    f2, _, t2, S2 = spectrum26(sweep, 512, 256, 4)
    x = ((a >= .4) & (a < 1.5)) + .45*((a >= .95) & (a < .97))
    noisy = x+.14*rng.normal(size=a.size)
    den, h = haar26(noisy, 5, .14)
    assert np.max(abs(haar26(noisy, 5, 0)[0]-noisy)) < 1e-12
    print("Threshold and two RMSEs", h, np.sqrt(((noisy-x)**2).mean()), np.sqrt(((den-x)**2).mean()))

    # Construct masks directly on the unsorted Fourier grid.
    nx, ny = np.meshgrid(np.arange(1, 193), np.arange(1, 130))
    ref = ((nx-92)**2+(ny-65)**2 < 42**2).astype(float)
    ref[:, 150:153] = .7
    im = ref+.16*rng.normal(size=ref.shape)
    m, n = im.shape
    k2 = np.fft.fftfreq(n)**2+np.fft.fftfreq(m)[:, None]**2
    filtered = np.empty((m, n, 2))
    for j, mask in enumerate([k2 <= .13**2, np.exp(-k2/(2*.09**2))]):
        result = np.fft.ifft2(np.fft.fft2(im)*mask)
        assert abs(result.imag).max() < 1e-12
        filtered[:, :, j] = result.real

    # Fit the real channel of a phase-corrected free induction decay.
    dt = .0005
    time = np.arange(207)*dt
    fid = 4.75*np.exp(-time/.010)+.11*(rng.normal(size=207)+1j*rng.normal(size=207))
    def profile(b):
        return profile26(b, time, fid.real, np.full_like(time, .11))
    opt = minimize_scalar(lambda b: profile(b)[0], bounds=(.001, .05),
                          method="bounded", options={"xatol": 1e-12})
    chi, p = profile(opt.x)
    fit = p[0]*np.exp(-time/p[1])+p[2]
    line = np.polyval(np.polyfit(time, fid.real, 1), time)
    sp = dt*np.fft.fftshift(np.fft.fft(fid, 2048))
    hz = np.fft.fftshift(np.fft.fftfreq(2048, dt))
    print("FID A, b, C, chi-square, line chi-square", p, chi, np.sum(((fid.real-line)/.11)**2))
    return SimpleNamespace(t=t, u=u, v=v, tm=(t[:-1]+t[1:])/2, tc=t[4:-4], tr=t[8:],
                           avg=avg, f=f, P=P, Pv=Pv, a=a, sweep=sweep, f1=f1, f2=f2,
                           t1=t1, t2=t2, S1=S1, S2=S2, x=x, noisy=noisy, den=den,
                           ref=ref, im=im, filtered=filtered, time=time, fid=fid,
                           fit=fit, lin=line, sp=sp, hz=hz, p=p)


if __name__ == "__main__":
    signal26()
