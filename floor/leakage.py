"""Limits on phase-dependent leakage from a constant W2 neighbour, in mJy."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent


def run():
    catalogue = pd.read_csv(ROOT.parent / "magnetic/neighbours.csv")
    magnitude = catalogue.loc[catalogue.name == "LHS 1817", "neighbour2"].item()
    flux = 171787. * 10**(-.4 * magnitude)
    minimum = pd.read_csv(ROOT / "visits.csv").groupby("early").scale.min()
    point = pd.read_csv(ROOT / "matched_sides.csv").query("part == 'all' and width == .125")
    intervals = pd.read_csv(ROOT / "matched_errors.csv").query("mode == 'orbit_scans'")
    rows = []
    for r in point.itertuples():
        scale = minimum.loc[r.early]
        assert scale > 0
        late = flux / scale
        for e in intervals[intervals.early == r.early].itertuples():
            # A single phase loss can be biased by [-late, flux]. Subtracting
            # two such losses allows either sign up to the sum of those bounds.
            minus, plus = (flux + late, flux + late) if e.metric == "difference" else (flux, late)
            x = getattr(r, e.metric)
            rows.append(dict(early=r.early, metric=e.metric, flux=flux, min_scale=scale,
                             late_cap=late, observed=x, low=x-minus, high=x+plus,
                             outer_low=e.lo-minus, outer_high=e.hi+plus,
                             required_flux=abs(x)/(1+1/scale) if e.metric == "difference" else None))
    z = pd.DataFrame(rows)
    print(z.round(4).to_string(index=False))
    z.to_csv(ROOT / "leakage.csv", float_format="%.10g", lineterminator="\n", index=False)


if __name__ == "__main__":
    run()
