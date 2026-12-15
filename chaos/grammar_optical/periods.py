"""Re-evaluate frozen memory predictions after fitting a periodic component."""
import sys
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

from model import HERE, Exposure, MIN, apply
from records import bank, csv, panel, read_visit


def peak(t, y):
    """Dominant floating-mean sinusoid in cycles per day, unweighted."""
    n = int(np.ceil((20.-.1)*np.ptp(t)*16))+1
    grid = np.linspace(.1, 20., n)
    ls = LombScargle(t, y, fit_mean=True, center_data=True, normalization="standard")
    initial = ls.power(grid, method="fast", assume_regular_frequency=True)
    loc = np.flatnonzero((initial[1:-1] >= initial[:-2]) &
                         (initial[1:-1] >= initial[2:]))+1
    candidates = np.unique(np.r_[0, n-1, loc[np.argsort(initial[loc])[-5:]]])

    def power(f):
        return float(ls.power(f, method="cython"))

    tested = []
    for i in candidates:
        lo, hi = grid[max(0, i-1)], grid[min(n-1, i+1)]
        tested.append((power(grid[i]), grid[i]))
        fit = minimize_scalar(lambda f: -power(f), bounds=(lo, hi), method="bounded",
                              options={"xatol": 1.e-10})
        assert fit.success
        tested.append((-fit.fun, fit.x))
    power1, freq = max(tested)
    return float(freq), float(power1)


def remove_period(v):
    """Fit the same frequency separately in the two apertures. Preserve the sky."""
    t = (v.t-v.t[0])/720.
    f, p = peak(t, v.values[0])
    theta = 2*np.pi*f*t[:, None]*np.arange(1, 5)
    design = np.column_stack((np.ones(len(t)), np.cos(theta), np.sin(theta)))
    y = v.values[:2].T
    beta = np.linalg.lstsq(design, y, rcond=None)[0]
    residual = v.values.astype(float, copy=True)
    residual[:2] -= (design[:, 1:]@beta[1:]).T
    fraction = 1.-np.var(residual[:2], axis=1)/np.var(y, axis=0)
    assert fraction[0] >= p-1.e-7 and np.array_equal(residual[2], v.values[2])
    info = dict(period_days=1/f, freq_day=f, power=p, pdc_fraction=float(fraction[0]),
                sap_fraction=float(fraction[1]))
    return Exposure(v.cad, v.t, residual, v.crowd), info


def targets():
    d = pd.read_csv(HERE/"old_B_controls.csv")
    assert len(d) == d.TICID.nunique() == 26 and d.track.eq("memory").all()
    return d


def run():
    tables = bank("old")
    rows = []
    for stage in ("A", "B"):
        data = {r["TICID"]: r for r in panel("old", stage)}
        for s in targets().itertuples():
            r = data[s.TICID]
            v = read_visit(r)
            cfg = tables[str(s.TICID)]["memory"]
            assert cfg["mode"] > 0
            before, _ = apply(v, cfg)
            residual, info = remove_period(v)
            after, _ = apply(residual, cfg)
            assert before["chunks"] == after["chunks"]
            assert before["sky"] == after["sky"]
            rows.append(dict(TICID=s.TICID, stage=stage, sector=r["sector"], clear=s.clear,
                             samples=len(v.cad), chunks=before["chunks"], mode=cfg["mode"],
                             **info, original=before["margin"], original_pdc=before["pdc"],
                             original_sap=before["sap"], sky=after["sky"],
                             residual_pdc=after["pdc"], residual_sap=after["sap"],
                             residual=after["margin"], passes=after["passed"]))
    csv("periods.csv", rows)


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    # Uneven sampling, known period and two different aperture responses.
    t = np.delete(np.arange(0., 18., 1/720), np.arange(1555, 2700))
    phi = 2*np.pi*6.053*t
    y = np.array([4+np.sin(phi), 3+np.cos(phi)+.3*np.sin(4*phi), np.cos(3*phi)])
    obs = Exposure(np.rint(t*720).astype(int), t*720+.5, y, 1.)
    res, fit = remove_period(obs)
    assert abs(fit["freq_day"]-6.053) < 1.e-6
    assert np.max(np.std(res.values[:2], axis=1)) < .0001
    np.testing.assert_array_equal(res.values[2], y[2])

    d = pd.read_csv(HERE/"periods.csv")
    sel = targets().set_index("TICID")
    assert len(d) == 52 and not d.duplicated(["TICID", "stage"]).any()
    assert set(d.stage) == {"A", "B"}
    for stage in ("A", "B"):
        z = d[d.stage == stage].set_index("TICID").sort_index()
        assert z.index.equals(sel.sort_index().index)
        assert z.clear.equals(sel.sort_index().clear)
        old = pd.read_csv(HERE/f"old_{stage}.csv")
        old = old[old.track == "memory"].set_index("TICID").loc[z.index]
        assert z.sector.equals(old.sector) and old.passed.all()
        if stage == "B":
            np.testing.assert_allclose(z.original, old.margin, atol=1e-10, rtol=0)
            np.testing.assert_allclose(z.original_pdc, old.pdc, atol=1e-10, rtol=0)
        np.testing.assert_allclose(z.freq_day*z.period_days, 1., atol=1e-10, rtol=0)
        assert z.period_days.between(.05, 10.).all() and (z.chunks >= 8).all()
        assert (z.pdc_fraction >= z.power-1e-7).all()
        assert z.pdc_fraction.between(0, 1).all() and z.sap_fraction.between(0, 1).all()
        for col in ("original", "residual"):
            np.testing.assert_allclose(np.minimum(z[col+"_pdc"], z[col+"_sap"])-np.maximum(0, z.sky),
                                       z[col], atol=2e-12, rtol=0)
        assert z.passes.equals(z.residual.ge(MIN))
        print(stage, "usable, retained, retained among surrogate winners", len(z),
              z.passes.sum(), (z.passes & z.clear).sum())
        print("TIC 31381302", z.loc[31381302, ["sector", "period_days", "original", "residual"]].to_dict())
        assert abs(z.at[31381302, "period_days"]*24-3.965) < .001
        assert z.at[31381302, "residual"] < 0
    a = d[d.stage == "A"].set_index("TICID").sort_index()
    b = d[d.stage == "B"].set_index("TICID").sort_index()
    mask = pd.read_csv(HERE.parent/"grammar_transits/targets.csv").set_index("TICID").loc[b.index]
    loss = mask.selective.eq(True)
    assert a.passes.sum() == 7 and b.passes.sum() == 6 and (a.passes & b.passes).sum() == 5
    assert b.original.idxmax() == 31381302 and b.clear.sum() == 17
    assert (b.clear & ~b.passes).sum() == 14 and (loss & ~b.passes).sum() == 3
    assert (loss | ~b.passes).sum() == 23 and ((loss | ~b.passes) & b.clear).sum() == 17
    assert set(b.index[b.clear & b.passes]) == {35516889, 100100827, 134537478}
    print("B losses under either diagnostic", (loss | ~b.passes).sum(), "of 26")


if __name__ == "__main__":
    if sys.argv[1:] == ["run"]:
        run()
    elif sys.argv[1:] not in ([], ["verify"]):
        raise SystemExit("Use periods.py run or periods.py verify")
    verify()
