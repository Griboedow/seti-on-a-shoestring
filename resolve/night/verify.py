"""Independent direct regression with explicit constants for all training groups."""
from pathlib import Path
from statistics import median
import numpy as np
import pandas as pd
from scipy.linalg import lstsq
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.utils import iers
from astropy.time import Time

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]
iers.conf.auto_download = False


def inputs():
    d = pd.read_csv(ROOT / "optical.csv.gz")
    times = pd.read_csv(PROJECT / "outside/coincide/mearth.csv.gz")
    keep = times.good & times.bjd.between(2457023.5, 2457388.5, inclusive="left")
    assert len(d.merge(times[keep], on=["tel","bjd"], validate="one_to_one")) == len(d) == keep.sum()
    d["unit"] = (d.bjd - .25).astype(int)
    d["block"] = list(zip(d.unit,d.version,d.segment,abs(d.angle) > 90))
    d["value"] = -40*np.log(10)*d.mag
    d["sd"] = np.maximum(.2, 40*np.log(10)*d.err)
    tables = {"ME" + str(t): g.sort_values("bjd").reset_index(drop=True)
              for t,g in d.groupby("tel")}
    w = pd.read_csv(PROJECT / "floor/target.csv").query("run == 'neo'")
    w = w.merge(pd.read_csv(PROJECT / "five/remnant/scales.csv"), on="scan_id").sort_values("mjd")
    t = Time(w.mjd.values, scale="utc", format="mjd", location=EarthLocation(0,0,0,unit="m"))
    pos = SkyCoord(91.37515254236,60.81940106397,unit="deg")
    w["bjd"] = (t.tdb + t.light_travel_time(pos)).jd
    w["unit"] = w["block"] = w.visit
    w["value"] = 100*np.log(w.y)
    w["sd"] = 100 / (w.y*np.sqrt(w.w))
    tables["W2"] = w.reset_index(drop=True)
    return tables


def regress(data, model, selected, omit, clock):
    test = data.unit == omit
    training = ~test & (data.unit != selected)
    ts = data.bjd.values
    phi = (ts-clock.epoch)/clock.period % 1 * (2*np.pi)
    theta = np.column_stack((np.sin(phi), np.cos(phi), np.sin(2*phi), np.cos(2*phi)))
    if model in ("joint","conditions"):
        weather = data[["fwhm","common","zero","airmass"]].values
        theta = weather if model == "conditions" else np.column_stack((theta,weather))
    observed = data.value.values
    if model == "field":
        observed = 100*np.log(data.y.values / data["all"].values)
    intercepts = pd.get_dummies(data.loc[training,"block"], dtype=float).values
    X = np.column_stack((theta[training],intercepts))
    e = data.sd.values[training]
    coef = lstsq(X/e[:,None], observed[training]/e, lapack_driver="gelsy")[0]
    return observed, theta @ coef[:theta.shape[1]]


def verify():
    tables = inputs()
    clock = pd.read_csv(PROJECT / "epoch/fits.csv").query(
        "band=='rv' and mode=='joint' and not elliptic").iloc[0]
    checks = pd.read_csv(ROOT / "forecasts.csv")
    published = pd.read_csv(PROJECT / "outside/coincide/optical.csv")
    for (name, model, unit), group in checks.groupby(["series","model","unit"]):
        data = tables[name]
        ref = 5 if name=="W2" else 2457289
        obs, pred = regress(data, model, ref, unit, clock)
        for r in group.itertuples():
            first, second = [list(map(int, x.split())) for x in [r.rows1, r.rows2]]
            both = data.iloc[first + second]
            assert set(both.unit) == {unit} and both.block.nunique() == 1
            if r.selected:
                assert unit == ref
                if name == "W2":
                    assert list(both.scan_id) == ["63976a","63980a"]
                else:
                    known = published[published.tel == int(name[-1])]
                    np.testing.assert_allclose(sorted(known.bjd), sorted(both.bjd), rtol=0, atol=1e-8)
            else:
                assert unit != ref
            for values, expected in [(obs,r.observed), (pred,r.predicted)]:
                value = median(values[second]) - median(values[first])
                assert abs(value - expected) < 1e-6, (value,expected)
    pairs = pd.read_csv(ROOT / "paired.csv")
    summary = pd.read_csv(ROOT / "summary.csv")
    for row in summary.itertuples():
        table = pairs if row.series == "paired" else checks[checks.series == row.series]
        table = table[table.model == row.model]
        g = table[~table.selected]
        assert len(g) == row.pairs and g.unit.nunique() == row.units
        def fraction(mask):
            return mask.groupby(g.unit).mean().mean()
        assert fraction(g.residual.abs() <= row.abs_q95+1e-8) >= .95 - 1e-8
        assert fraction(g.residual.abs() < row.abs_q95-1e-8) < .95 + 1e-8
        actual = table[table.selected].residual.item()
        assert abs(fraction(g.residual.abs() >= abs(actual))-row.as_large) < 1e-8
        for amplitude in [0,1,3,5]:
            detected = fraction(g.residual-amplitude < -row.abs_q95-1e-8)
            assert abs(detected - getattr(row, "power_"+str(amplitude))) < 1e-8
    print(len(checks), "forecasts checked by direct regression,", len(summary), "calibrations verified")


if __name__ == "__main__":
    verify()
