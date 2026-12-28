"""Visual checks for lab26."""
import numpy as np
import matplotlib.pyplot as plt


def plots26(C, D, F):
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    a.semilogy(np.maximum(C.err, np.finfo(float).eps))
    a.set(xlabel="Order", ylabel="Matrix error")
    b.plot(D.time, D.fid.real, '.', D.time, D.fit)
    b.set(xlabel="Time (s)", ylabel="FID (mV)")
    c.plot(D.f, 10*np.log10(np.column_stack([D.P, D.Pv])))
    c.set(xlabel="Frequency (Hz)", ylabel="PSD (dB re 1 V²/Hz)")
    c.legend(["Centered", "Differences"])
    d.hist(F.R, bins=50, density=True)
    x = np.linspace(0, 5, 200)
    d.plot(x, x*np.exp(-x**2/2))
    d.set(xlabel="Radius", ylabel="Density")
    fig, ax = plt.subplots(layout="constrained")
    ax.plot(F.k, F.p, 'o', F.k, F.ph, '.', F.k, F.q, 's', F.k, F.qh, '+')
    ax.set(xlim=(-30, 30), xlabel="Position", ylabel="Probability")
    ax.legend(["Free", "Simulated free", "Reflected", "Simulated reflected"])
    plt.show()


if __name__ == "__main__":
    from lab26 import lab26
    plots26(*lab26(False))
