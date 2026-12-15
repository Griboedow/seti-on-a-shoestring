"""Exploratory comparison on scans shared by target and one bright control at a time."""

import numpy as np
import pandas as pd

from analyze import coeff, mad, scans
from prepare import ROOT, TARGET
from shared import MEANS, PK, save


def compare(panel, run, b):
    v = panel.pivot(index="scan_id", columns="designation", values="flux")
    phi = panel.groupby("scan_id").phase.mean().loc[v.index].to_numpy()
    a = 2 * np.pi * (phi - PK[run])
    x = np.column_stack([np.ones(len(phi)), np.cos(a), np.sin(a)])
    target = v[TARGET].values
    controls = []
    for name in sorted(set(v.columns) - {TARGET}):
        f = v[name].values
        g = np.isfinite(f) & np.isfinite(target)
        u = np.sort(phi[g])
        if len(u) < 8 or np.diff(np.r_[u, u[0] + 1]).max() > 0.4:
            continue
        ii = np.flatnonzero(g)

        def pair(i, f=f):
            return coeff(x[i], target[i])[1], coeff(x[i], f[i])[1]

        on, off = pair(ii)
        remove = np.array([pair(ii[ii != j]) for j in np.arange(len(phi))])
        controls.append(
            {
                "run": run,
                "band": b,
                "designation": name,
                "n": len(ii),
                "target": on,
                "control": off,
                "difference": on - off,
                "jack": remove[:, 0] - remove[:, 1],
            }
        )
    df = pd.DataFrame(controls)
    loo = np.median(np.stack(df.jack.values), axis=0)
    out = {
        "run": run,
        "band": b,
        "nstars": len(df),
        "negative": int((df.control < 0).sum()),
        "difference_mJy": df.difference.median() * MEANS[run, b],
        "jack_mJy": loo.std() * np.sqrt(len(loo) - 1) * MEANS[run, b],
        "spread_mJy": mad(df.difference) * MEANS[run, b],
        "low_mJy": df.difference.min() * MEANS[run, b],
        "high_mJy": df.difference.max() * MEANS[run, b],
    }
    return df.drop(columns="jack"), out


def main():
    phot = pd.read_csv(ROOT / "photometry.csv").query("method=='primary'")
    v = scans(phot)
    pairs = []
    rows = []
    for (run, b), s in v.groupby(["run", "band"]):
        pair, r = compare(s, run, b)
        pairs.append(pair)
        rows.append(r)
    save(pd.concat(pairs), "matched_scans.csv")
    d = pd.DataFrame(rows)
    save(d, "matched_summary.csv")
    print(d.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
