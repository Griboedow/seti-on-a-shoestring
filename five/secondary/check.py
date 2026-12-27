"""Check the stored optima and the thermal integral without any download."""
from itertools import product

import numpy as np
import pandas as pd
from scipy.integrate import quad

from envelope import C2, HERE, SIZES, integrated_q, observation


def planck_check():
    errors = []
    for a, beta, t in product(SIZES, (1, 2), (40, 70, 100, 200, 500, 1500, 3000, 3400, 4000)):
        split = C2 / (2*np.pi*a*t)

        def kernel(x):
            return x**3 / np.expm1(x) * min(1., (x/split)**beta)

        area, _ = quad(kernel, 0, 100, points=[min(100, split)], epsabs=1e-16, epsrel=1e-11)
        expected = area * 15/np.pi**4 * t**4
        errors.append(abs(integrated_q(float(t), a, beta)/expected - 1))
    print("Maximum relative thermal error in", len(errors), "cases", max(errors))
    assert max(errors) < 1.e-7


def mixture_check():
    sep = observation()[-1]
    limits = pd.read_csv(HERE / "limits.csv")
    assert len(limits) == 44
    assert (limits.separated == (sep - limits.offset_arcsec >= .15)).all()
    assert set(limits.loc[~limits.separated, "case"]) == {"combined"}
    nominal = limits[(limits.case == "base") & (limits.family == 2)]
    assert np.ptp(nominal.offset_arcsec) < .0001
    assert (nominal.offset_arcsec.between(.3135, .314)).all()
    examples = pd.read_csv(HERE / "mixtures.csv")
    groups = examples.groupby(["case", "family", "objective"])
    for (tag, family, name), m in groups:
        step = .1 if name.startswith("fine_") else 2
        chosen = limits[(limits.case == tag) & (limits.family == family) & (limits.step == step)]
        assert len(chosen) == 1
        row = chosen.iloc[0]
        np.testing.assert_allclose(m.weight3.sum(), 1, atol=1e-8)
        f = m.weight3 * m.mJy
        np.testing.assert_allclose(f/f.sum(), m.weight12, atol=1e-8)
        assert m.weight3 @ m.total4 <= 1+1e-7
        assert m.weight3 @ m.luminosity <= .1+1e-7
        if name.endswith("offset"):
            np.testing.assert_allclose(f @ m.arcsec / f.sum(), row.offset_arcsec)
        elif name.endswith("outer"):
            np.testing.assert_allclose(f[m.arcsec >= sep].sum()/f.sum(), row.outer_fraction)
        else:
            np.testing.assert_allclose(f.sum(), row.min_mJy)
    print("Verified", len(groups), "mixtures and", len(limits), "scenario rows")


if __name__ == "__main__":
    planck_check()
    mixture_check()
