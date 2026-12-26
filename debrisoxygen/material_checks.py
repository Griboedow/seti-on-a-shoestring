"""Audit support bounds by direct extrema of the unreduced stellar table."""
import numpy as np
import pandas as pd

from contrast import CUT, extreme, new_stars
from minerals import PLANES, polygons, references
from budget import catalog, read_vector


def geometry():
    refs = references()
    assert len(refs) == 958
    rng = np.random.default_rng(8149)
    for i, row in pd.concat([catalog(), new_stars()]).iterrows():
        for plane in PLANES:
            if any(not row["t_"+name] for name in plane):
                continue
            t = read_vector(row, plane, "t_{}")
            if not (t > 0).all():
                continue
            outer, inner = polygons(refs, row, plane, 1, 64)
            pts = refs[list(plane)].to_numpy()
            r = pts[:, :2]/pts[:, 2:]
            scale = np.exp(float(row.t_Mg)*np.linspace(0, 1, 65)[:, None]*(1/t[2]-1/t[:2]))
            directions = rng.normal(size=(80, 2))
            poly = np.vstack([10.**p for p in outer])
            test = (poly @ directions.T).max(axis=0)
            for vec, value in zip(directions, test):
                best = np.where(vec > 0, np.maximum(scale[1:], scale[:-1]),
                                np.minimum(scale[1:], scale[:-1]))
                raw = (r @ (vec*best).T).max()
                np.testing.assert_allclose(raw, value, rtol=1e-10)
            lo, hi = extreme(outer)
            a, b = extreme(inner)
            assert lo <= a+1e-10 and b <= hi+1e-10
            direct = []
            for side in outer:
                positions = np.linspace(10.**side[:-1], 10.**side[1:], 301)
                direct.extend(np.log10(positions[:, :, 1]/np.sqrt(positions[:, :, 0])).ravel())
            assert min(direct) >= lo-1e-9 and max(direct) <= hi+1e-9
            np.testing.assert_allclose([min(direct), max(direct)], [lo, hi], atol=1e-5)


def audit():
    for stage, count in [("original", 13), ("transfer", 2)]:
        df = pd.read_csv(stage+"_contrast.csv")
        assert len(df) == count*6
        np.testing.assert_array_equal(df.side, (df.zhigh >= CUT).astype(int)-(df.zlow <= -CUT).astype(int))
        side = df[df.horizon == 1].groupby("id").side.sum()
        assert side[side.abs() == 2].index.tolist() == ([] if stage == "original" else [229])
        trials = pd.read_csv(stage+"_rates.csv")
        assert len(trials) == count*7 and trials.trials.eq(512).all()
        assert not trials.loc[trials["shift"].eq(0), ["above", "below"]].to_numpy().any()
    stress = pd.read_csv("stress.csv")
    assert len(stress) == 4*201*2
    one = stress[(stress.horizon == 1) & (stress.element == "Ti")]
    assert (one.margin > CUT).all() and (one.floor < CUT).all()
    assert pd.read_csv("mineral_forecast.csv").id.tolist() == [204]
    assert not pd.read_csv("mixtures.csv")[["both_low", "both_high"]].to_numpy().any()


if __name__ == "__main__":
    geometry()
    audit()
    print("Verified outer hulls against all references, contrast extrema, transfers and count tables.")
