"""Three independent trials. Rows index efficiency and columns count hits."""

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import trapezoid


def main():
    p = np.linspace(0, 1, 601)
    mass = np.column_stack(((1-p)**3, 3*p*(1-p)**2, 3*p**2*(1-p), p**3))
    np.testing.assert_allclose(mass.sum(axis=1), 1)
    likelihood = mass[:, 2]  # two observed hits
    j = likelihood.argmax()
    relative = likelihood / likelihood[j]
    prior = 2 * (1 - p)
    weights = likelihood * prior
    posterior = weights / trapezoid(weights, p)
    print("MLE, peak, integrated likelihood, integrated posterior")
    print(p[j], likelihood[j], trapezoid(likelihood, p), trapezoid(posterior, p))
    assert abs(p[j] - 2/3) < 1e-12
    assert abs(trapezoid(likelihood, p) - 0.25) < 1e-6
    np.testing.assert_allclose(posterior, 30 * p**2 * (1-p)**2, atol=1e-8)

    _, (a, b, c) = plt.subplots(1, 3, figsize=(10, 4), layout="constrained")
    a.bar(range(4), mass[300], color="teal")
    a.set(title="(a) p = 1/2", xlabel="Hits k", ylabel="Probability", xticks=range(4))
    b.plot(p, relative, color="#b04020", lw=2)
    b.set(title="(b) k = 2", xlabel="Efficiency p", ylabel="Relative likelihood")
    c.plot(p, posterior, color="#664291", lw=2)
    c.set(title="(c) Prior 2(1−p)", xlabel="Efficiency p", ylabel="Posterior density")
    plt.show()


if __name__ == "__main__":
    main()
