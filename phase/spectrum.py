"""Check whether varying only the area of a fixed-color 582 K component is sufficient."""

import numpy as np
import pandas as pd

from orbit import harmonics
from retrieve import ROOT
from wise import PHOT, SEED, series, visit


def calc(d, draw):
    t, y, e = series(d)
    X = np.column_stack([np.ones(len(t)), harmonics(t)])[draw]
    A = X / e[draw, None]
    z = y[draw] / e[draw]
    cross = np.einsum("bni,bn->bi", A, z)
    lhs = np.einsum("bni,bnj->bij", A, A)
    return (np.linalg.pinv(lhs) @ cross[:, :, None])[:, :, 0]


def test():
    data = pd.read_csv(ROOT / "wise.csv")
    data = data[(data.source == "LHS1817") & data.quality & (data.run == "four")]
    t = pd.read_csv(ROOT.parent / "infrared" / "model_colors.csv")
    k = 10 ** (-0.4 * (t["W3-W2"].to_numpy() - (PHOT[3] - PHOT[2])))
    f = k[t.T_K.to_numpy() == 582].item()
    bands = [visit(data[data.band == b]).set_index("scan_id") for b in (1, 2, 3)]
    use = bands[2].index
    gen = np.random.default_rng(SEED + 992)
    draw = np.vstack(
        [np.arange(len(use)), gen.integers(len(use), size=(19999, len(use)))]
    )
    ok = np.array([len(np.unique(row)) >= 6 for row in draw])
    draw = draw[ok]
    b1, b2, b3 = [calc(d.loc[use], draw) for d in bands]
    z1, z2, z3 = [b[:, 1] + 1j * b[:, 2] for b in (b1, b2, b3)]
    # Multiplication by f converts a W2 fractional photospheric excess to W3.
    ratio = abs(z3) / abs(z2)
    gray = (f * z2 - z3) / (f - 1.0)
    warm = (z3 - z2) / (f - 1.0)
    rows = []
    for name, q in [
        ("W1_amplitude_on_mag8_scale", abs(z1)),
        ("W2_amplitude", abs(z2)),
        ("W3_amplitude", abs(z3)),
        ("W3_over_W2", ratio),
        ("required_W2_at_582K", abs(z3) / f),
        ("unexplained_W2_at_582K", abs(z2 - z3 / f)),
        ("gray_if_two_components", abs(gray)),
        ("warm_W2_if_two_components", abs(warm)),
    ]:
        a, b = np.quantile(q[1:], [0.025, 0.975])
        rows.append(
            {
                "test": name,
                "estimate": q[0],
                "paired_boot_lo": a,
                "paired_boot_hi": b,
                "draws": len(q) - 1,
                "template_ratio": f,
                "common_scans": len(use),
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "spectrum.csv", index=False, float_format="%.10g")
    print(df.round(5).to_string(index=False))


if __name__ == "__main__":
    test()
