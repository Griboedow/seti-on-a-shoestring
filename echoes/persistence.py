"""Explore whole-sector correlations and repeated peaks at the four frozen lags."""
import numpy as np
import pandas as pd

import analysis as a
from followup_data import FOLLOW


def main():
    base, y, _ = a.data()
    extra = pd.read_csv("additional_events.csv")
    yy = np.load(a.CACHE / "additional_snippets.npz")["y"]
    rng = np.random.default_rng(a.SEED + 419)
    records = []
    sectors = []
    for name, lags in FOLLOW.items():
        for minutes in lags:
            sign = np.sign(minutes)
            pick = abs(minutes) // 2 - a.LAGS[0]
            for h in ["early", "late", "new"]:
                table, arr = (extra, yy) if h == "new" else (base, y)
                ix = a.ids(table, name, h)
                sub = table.iloc[ix]
                obs = arr[ix]
                tpl, amp = a.profiles(obs)
                day = a.grouped(sub)
                sec = sub.sector.to_numpy()
                channels = {}
                for i, label in enumerate(["pdc", "sap", "background", "centroid_x", "centroid_y"]):
                    raw = a.response(obs, channel=i, sign=sign, template=tpl)
                    channels[label] = a.score(a.matrix(raw, amp, day))[pick]
                z = a.response(obs, sign=sign, template=tpl)
                day_curve = a.score(a.matrix(z, amp, day))
                # All events in a sector share their lag rotation. This is a
                # diagnostic with coarse p-value resolution for few sectors.
                full = a.matrix(z, amp, sec)
                score = a.score(full)[pick]
                if len(full) == 1:
                    p = np.mean(full[0, pick // a.WIDTH] >= score - 1e-12)
                else:
                    p = a.ptail(a.random_fixed(full, pick, rng), score)
                pos = []
                for sector in np.unique(sec):
                    here = sec == sector
                    single = a.score(a.matrix(z[here], amp[here], day[here]))[pick]
                    pos.append(single > 0.)
                    sectors.append(dict(name=name, lag_min=minutes, half=h, sector=sector,
                                        n=int(here.sum()), score=single))
                doubled = np.flatnonzero(a.LAGS == abs(minutes))
                half = np.flatnonzero(a.LAGS * 4 == abs(minutes))
                records.append(dict(name=name, lag_min=minutes, half=h, n=len(ix), **channels,
                                    sectors=len(full), sectors_positive=sum(pos),
                                    sector_score=score, sector_p_descriptive=p,
                                    half_lag_score=day_curve[half[0]] if len(half) else None,
                                    double_lag_score=day_curve[doubled[0]] if len(doubled) else None))
    result = pd.DataFrame(records)
    result.to_csv("persistence.csv", index=False, float_format="%.9g")
    pd.DataFrame(sectors).to_csv("by_sector.csv", index=False, float_format="%.9g")
    print(result.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
