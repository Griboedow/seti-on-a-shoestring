"""Reintegrate native target pixels by quadrature and independently fit all contrasts."""
from pathlib import Path
import math
import numpy as np
import pandas as pd
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]


def area(x,y,r):
    """Integrate the clipped disk height across each boundary pixel."""
    if math.hypot(abs(x)+.5,abs(y)+.5) <= r:
        return 1.
    if math.hypot(max(0,abs(x)-.5),max(0,abs(y)-.5)) >= r:
        return 0.
    def height(u):
        z = math.sqrt(max(0,r*r-u*u))
        return max(0., min(y+.5,z)-max(y-.5,-z))
    knots = [-r,r]
    for v in [y-.5,y+.5]:
        if abs(v)<r:
            edge = math.sqrt(r*r-v*v)
            knots.extend([-edge,edge])
    return quad(height,x-.5,x+.5,points=knots,epsabs=1e-10)[0]


def verify_pixels():
    stamps = pd.read_csv(ROOT / "stamps.csv.gz")
    fractions = pd.read_csv(ROOT / "fractions.csv.gz")
    source = pd.read_csv(ROOT / "photometry.csv.gz").query("role=='target'").set_index("index")
    table = pd.read_csv(ROOT / "responses.csv.gz")
    table = table[table.designation == source.designation.iloc[0]].set_index("index")
    assert len(source) == 13 and not stamps.sat.any()
    for i, d in stamps.groupby("index"):
        if i==9:
            core = d.iloc[6*13+6]
            assert core["mask"] == 2 and core.bad and np.isnan(core.value) and np.hypot(core.dx,core.dy)<.2
        for r in [2.,3.5,5.]:
            w = np.array([area(x,y,r) for x,y in zip(d.dx,d.dy)])
            assert abs(sum(w)-np.pi*r*r) < 1e-7
            flux = w @ d.value.mask(d.bad,0).values
            if (w[d.bad]>1e-9).any():
                assert pd.isna(source.loc[i,f"sum{r}"])
            else:
                assert abs(source.loc[i,f"sum{r}"] - flux) < .001
            for key, flag in [("core",False),("spatial",True)]:
                loss = w @ (d.bad.values * fractions.loc[d.index,f"{flag}_{r}"].values)
                assert abs(table.loc[i,f"{key}_loss{r}"]-loss) < 1e-8
                np.testing.assert_allclose(table.loc[i,f"{key}{r}"],flux/(1-loss),atol=.001,rtol=0)
    print("All 13 target stamps, 3 radii, 2 corrections verified")


def check_contrasts():
    scans = pd.read_csv(ROOT / "scans.csv")
    fits = pd.read_csv(ROOT / "contrasts.csv")
    data = pd.read_csv(PROJECT / "floor/target.csv").set_index("scan_id")
    phase = pd.read_csv(PROJECT / "epoch/fits.csv").query(
        "mode=='joint' and band=='rv' and not elliptic").combined_W2.item()
    first, second = "63976a", "63980a"
    checked = 0
    for row in fits[fits.paired].itertuples():
        s = scans[(scans["mode"]==row.mode) & (scans.radius==row.radius)]
        m = s[s.method==("raw" if row.method.startswith("profile") else row.method)]
        m = m.set_index("scan_id").dropna(subset=["counts"])
        flux = m.counts if not row.method.startswith("profile") else m.profile_mjy
        if row.method == "profile_field":
            stars = pd.read_csv(PROJECT / "five/remnant/scales.csv").set_index("scan_id")
            flux = flux / stars.loc[m.index, "all"]
        observed = 100*(np.log(flux[second])-np.log(flux[first]))
        assert abs(observed-row.pair)<1e-6
        if pd.isna(row.predicted):
            continue
        def design(ids):
            t = (data.loc[ids,"phase"].values-phase)*2*np.pi
            return np.c_[np.ones(len(t)),np.cos(t),np.sin(t),np.cos(2*t),np.sin(2*t)]
        retained = m.drop([first,second]).index
        x = design(retained)
        w = (data.loc[retained,"y"]**2 * data.loc[retained,"w"]).values
        beta = np.linalg.solve((x.T*w)@x,(x.T*w)@(100*np.log(flux.loc[retained].values)))
        pred = design([first,second]) @ beta
        np.testing.assert_allclose([pred[1]-pred[0],beta[1]], [row.predicted,row.c1],
                                   atol=1e-6,rtol=0)
        checked += 1
    print(checked, "within-visit contrasts verified")
    checks = pd.read_csv(ROOT / "mask_trials.csv.gz")
    controls = checks[(checks.radius==3.5)&(checks.pattern==9)&(~checks.spatial)&(checks.center<=.35)]
    assert len(controls)==35 and controls.star.nunique()==25 and .0217<abs(controls.error).quantile(.9)<.0218
    for row in pd.read_csv(ROOT / "power.csv").to_dict("records"):
        trials = pd.read_csv(ROOT / "injections.csv")
        trials = trials[(trials["mode"]==row["mode"]) & (trials.radius==row["radius"])]
        base = trials[trials["drop"]==0][row["test"]].dropna()
        assert len(base)==row["n"]
        for drop, sample in trials.groupby("drop"):
            assert sum(sample[row["test"]]<base.quantile(.05))==row[f"hits_{drop}"]
    print("Central mask trial, control counts and injection thresholds verified")


if __name__ == "__main__":
    verify_pixels()
    check_contrasts()
