"""Descriptive peer check on original visits, independent of the selection score."""

import numpy as np
import pandas as pd
from acquire import ROOT, SCR
from search import write


def main():
    predictions = pd.concat(
        [pd.read_csv(ROOT / k) for k in ("nominations.csv", "short_nominations.csv")]
    )
    result = []
    for r in predictions.itertuples(index=False):
        with np.load(SCR / f"p{r.q}.npz") as raw:
            stars = pd.DataFrame(raw["star"])
            idx = raw["i"]
            flux = raw["flux"]
            time = raw["hmjd"]
            nref = raw["nref"]
            ref = raw["median"]
        target = stars.oid.values[idx] == r.oid
        magmatch = abs(stars.mag.values[idx] - r.mag) <= 0.30
        for num, t in enumerate([r.t1, r.t2], 1):
            for m in np.flatnonzero(target & (np.floor(t) == np.floor(time))):
                # Small quadrant and proximity to the ecliptic pole bound
                # differential light time. Guard against splicing two exposures.
                ok = abs(time - time[m]) <= 15 / 86400
                assert len(np.unique(idx[ok])) == ok.sum()
                peers = ok & ~target & magmatch
                assert peers.sum() >= 5
                values = flux[peers].astype(float)
                result.append(
                    {
                        "rank": r.rank,
                        "endpoint": num,
                        "hmjd": time[m],
                        "flux": flux[m],
                        "reference_n": nref[m],
                        "reference": ref[m],
                        "peers": peers.sum(),
                        "median": np.median(values),
                        "mad": 1.4826 * np.median(abs(values - np.median(values))),
                        "deeper": (values <= flux[m]).sum(),
                        "higher": (values >= 2 - flux[m]).sum(),
                    }
                )
    d = pd.DataFrame(result)
    write(d, "peers")
    print(d.round(5).to_string(index=False))


if __name__ == "__main__":
    main()
