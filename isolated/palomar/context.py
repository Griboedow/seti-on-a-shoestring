"""Descriptive image checks after the locked ground selection. No new cuts."""

import numpy as np
import pandas as pd
from inventory import ROOT
from nominate import reduction


def main():
    queue = pd.read_csv(ROOT / "queue.csv")
    cross = pd.read_csv(ROOT / "crossings.csv")
    n = pd.read_csv(ROOT / "nominations.csv")
    _, _, sky, d = reduction(queue, cross)
    d = d[d.expid.isin(n.expid) & d.support].copy()
    d["mag"] = d.oid.map(sky.set_index("oid").mag)
    d = d.merge(
        n[["rank", "expid", "q", "mag", "oid"]].rename(
            columns={"oid": "target", "mag": "g0", "q": "q0"}
        ),
        on="expid",
    )
    # Every supported isolated peer within a quarter magnitude in this exposure.
    # This is deliberately a separate check on the magnitude dependence of noise.
    peers = d[(d.oid != d.target) & (abs(d.mag - d.g0) <= 0.25)].copy()
    peers["same_quadrant"] = peers.q == peers.q0
    peers = peers[["rank", "oid", "same_quadrant", "mag", "loss", "z"]].sort_values(["rank", "oid"])
    peers.to_csv(ROOT / "peers.csv", index=False, float_format="%.10g")
    rows = []
    for r in n.itertuples(index=False):
        a = peers[peers["rank"] == r.rank]
        m = np.median(a.loss)
        mad = 1.4826 * np.median(abs(a.loss - m))
        rows.append(
            {
                "rank": r.rank,
                "n": len(a),
                "n_same": int(a.same_quadrant.sum()),
                "median": m,
                "mad": mad,
                "peer_z": (r.loss - m) / mad,
                "larger": int(sum(a.loss >= r.loss)),
                "opposite": int(sum(a.loss <= -r.loss)),
            }
        )
    result = pd.DataFrame(rows)
    result.to_csv(ROOT / "context.csv", index=False, float_format="%.10g")
    print(result.head(int(n.primary.sum())).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
