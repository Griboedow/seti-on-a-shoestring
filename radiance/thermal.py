"""Band-integrated grey radiance, projected area and limiting temperatures."""

from functools import cache

import numpy as np
from astropy.constants import c, h, k_B
from scipy.optimize import brentq

from sources import DIST, PC, SIG, response

C = c.value
H = h.value
K = k_B.value
AREF = 1.0e17
PREF = 1.0e22


class Planck:
    """Trapezoid sum S_band = sum_j coeff_j / expm1(x_j / T), per 10^17 m²."""

    def __init__(self, stretch=1.0, beta=0.0, knee=10.0, legacy_ks=False):
        self.stretch, self.beta, self.knee = stretch, beta, knee
        self.x = []
        self.coeff = []
        for j in range(5):
            w, q = response(j, stretch, legacy_ks=legacy_ks)
            x = H * C / K / w
            step = (
                np.r_[np.diff(w)[0], np.diff(w[:-1]) + np.diff(w[1:]), np.diff(w)[-1]]
                * 0.5
            )
            emiss = np.minimum(1.0, (knee / (w * 1.0e6)) ** beta)
            a = step * q * emiss * (2 * H * C**2) / w**5 * AREF / (DIST * PC) ** 2
            assert np.all(a >= 0)
            self.x.append(x[a > 0])
            self.coeff.append(a[a > 0])
        self.xmin = min(x.min() for x in self.x)
        self.rayleigh = np.array(
            [a @ (1.0 / x) for a, x in zip(self.coeff, self.x, strict=True)]
        )

    def evaluate(self, temperature):
        t = np.atleast_1d(np.asarray(temperature, dtype=float))
        assert np.all(t > 0)
        out = []
        # Bound peak memory independently of grid size.
        for start in range(0, len(t), 256):
            inv = 1.0 / t[start : start + 256, None]
            y = []
            for a, x in zip(self.coeff, self.x, strict=True):
                z = x[None, :] * inv
                y.append((np.exp(-z) / (-np.expm1(-z))) @ a)
            out.append(np.column_stack(y))
        return np.vstack(out)

    def spectrum(self, temperature):
        return self.evaluate([temperature])[0]

    def at(self, x_over_T):
        # Remove the coldest exponential from every band. Positive common
        # rescaling leaves all colour inequalities unchanged. The endpoints
        # give the limiting directions at infinite and zero temperature.
        z = np.atleast_1d(np.asarray(x_over_T, dtype=float))
        out = np.empty((len(z), 5))
        lo = z == 0
        hi = np.isinf(z)
        out[lo] = self.rayleigh * self.xmin
        for j, (a, x) in enumerate(zip(self.coeff, self.x, strict=True)):
            out[hi, j] = np.sum(a[x == self.xmin])
            r = x / self.xmin
            use = ~(lo | hi)
            v = z[use, None]
            out[use, j] = (
                np.exp(-(r - 1) * v) * (-np.expm1(-v)) / (-np.expm1(-r * v))
            ) @ a
        return out

    def colour(self, t):
        a = self.spectrum(t)
        return a[2] / a[3]

    def temp(self, ratio):
        return brentq(lambda v: self.colour(v) - ratio, 20.0, 1.0e7)


@cache
def model(stretch=1.0, beta=0.0, knee=10.0, legacy_ks=False):
    return Planck(stretch, beta, knee, legacy_ks)


def mean_power(t):
    return 4 * SIG * np.asarray(t) ** 4 * AREF / PREF


def test():
    g = model()
    t = np.array(
        [
            20,
            60,
            150,
            300,
            582,
            710,
            844,
            1004,
            1100,
            1200,
            1500,
            2000,
            3000,
            5000,
            10000.0,
        ]
    )
    f = g.evaluate(t)
    for T, v in zip(t, f, strict=True):
        print(
            f"{T:7.1f} K, W2/W3 {v[2] / v[3]:.5g}, W4/W3 {v[4] / v[3]:.5g}, W1/W2 {v[1] / v[2]:.5g}",
            np.round(v, 5),
        )
    np.testing.assert_allclose(
        f * np.expm1(g.xmin / t)[:, None], g.at(g.xmin / t), rtol=1.0e-11
    )
    print("Rayleigh–Jeans", g.rayleigh / g.rayleigh[3])
    print("Very cold", g.at(np.inf) / g.at(np.inf)[0, 3])


if __name__ == "__main__":
    test()
