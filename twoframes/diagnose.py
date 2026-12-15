"""Post-selection checks on frequency crowding, combs and receiver motion."""
import json

import numpy as np
import pandas as pd

from sky import ROOT, CACHE, scans
from screen import archive, geometry, shifted, nearest, VETO
from inject import bandwidth


def summary(q):
    a = shifted(q)
    target, others = a.loc[0], a.drop(0)
    return {col: {"observed": int(target[col]), "mean": others[col].mean(),
                  "p05_p50_p95": np.percentile(others[col], [5, 50, 95]).tolist(),
                  "ties_or_larger": int((others[col] >= target[col]).sum())} for col in a}


def comb(k, q, r, arrays):
    """Anchor a 1 kHz grid at the first pair and predict nearby non-candidate rows."""
    f, d, z = (x[r.start:r.stop].astype(float) for x in arrays)
    anchors = [q.b.iloc[0]]
    if abs((q.g.iloc[0]-anchors[0]+500) % 1000-500) > 5:
        anchors.append(q.g.iloc[0])
    candidates = np.unique(q[["b", "g"]].to_numpy().ravel())
    offsets = (candidates[:, None] - np.array(anchors)[None, :]+500) % 1000-500
    assignment = np.argmin(abs(offsets), axis=1)
    out = []
    for j, anchor in enumerate(anchors):
        used = candidates[assignment == j]
        predicted = np.rint((used-anchor)/1000).astype(int)
        grid = anchor + np.unique(predicted[:, None] + np.arange(-25, 26))*1000
        grid = grid[nearest(candidates, grid) > 5]
        # None of the candidate frequencies can count towards a confirmation.
        eligible = nearest(candidates, f) > 5
        pool = np.sort(f[eligible])
        med = np.median(d[np.isin(f, used)])
        similar = np.sort(f[eligible & (abs(d-med) <= .02)])
        out.append(dict(scan=k, hip=r.hip, anchor=int(anchor), median_slope=med,
                        assigned=len(used), max_abs_residual=abs(offsets[assignment == j, j]).max(),
                        new_predictions=len(grid), confirmed=(nearest(pool, grid) <= 5).sum(),
                        with_similar_slope=(nearest(similar, grid) <= 5).sum(),
                        minus250=(nearest(pool, grid-250) <= 5).sum(),
                        plus250=(nearest(pool, grid+250) <= 5).sum()))
    return out


def radio_bands(x):
    # NRAO's published interference bands, used here for context only.
    return x.between(1376e6, 1386e6) | x.between(1598e6, 1609e6)


def independent(a, refs, m, arrays, exact):
    """Check all central matches using predicted G windows, without histogram binning."""
    checked = []
    f0 = arrays[0]
    for r in a.itertuples():
        sl = slice(r.start, r.stop)
        f, d, z = (x[sl].astype(float) for x in arrays)
        ok = (z >= 25) & (((f >= 1.1e9) & (f < 1.2e9)) | ((f >= 1.35e9) & (f < 1.9e9)))
        b = np.where(ok & (abs(d - (r.dB/r.B)*f) <= .018))[0]
        g = np.where(ok & (abs(d - (r.dG/r.G)*f) <= .018))[0]
        g = g[np.argsort(f[g])]
        p = f[b]/r.B*r.G
        choose = (np.abs(p-f[b]) >= 20000) & (((p >= 1100016000) & (p < 1199984000))
                                                | ((p >= 1350016000) & (p < 1899984000)))
        x = p[choose]
        l, h = np.searchsorted(f[g], (x-15*r.G, x+15*r.G))
        for i, lo, hi in zip(b[choose][h>l], l[h>l], h[h>l]):
            for j in g[lo:hi]:
                if max(abs(r.dB*f[i]/r.B), abs(r.dG*f[j]/r.G)) < .025:
                    continue
                keep = True
                for other in refs[r.Index]:
                    ref = f0[m.at[other, "start"]:m.at[other, "stop"]]
                    keep &= abs(ref-f[i]).min() > VETO and abs(ref-f[j]).min() > VETO
                checked.append((r.Index, r.start+i, r.start+j, keep))
    expected = list(exact[["scan", "ib", "ig", "passed"]].itertuples(index=False, name=None))
    assert sorted(checked) == sorted(expected)


def main():
    m, (a, refs) = scans(), geometry()
    arrays = archive(m)
    p = pd.read_csv(CACHE / "pairs.csv")
    exact = p[p.bin == 0]
    independent(a, refs, m, arrays, exact)
    print("Independent check:", len(exact), "central pairs and all veto decisions")
    kept = exact[exact.passed]
    stats = pd.read_csv(CACHE / "counts.csv")
    width = np.array([bandwidth(r) for r in a.itertuples()])
    busy = radio_bands(p.b) | radio_bands(p.g)
    rows = []
    for k, q in kept.groupby("scan"):
        r = a.loc[k]
        rows.extend(comb(k, q, r, arrays))
    detail = pd.DataFrame(rows)
    detail.to_csv(ROOT/"comb.csv", index=False, float_format="%.8g", lineterminator="\n")
    print(detail.to_string(index=False))
    info = {"all": summary(p), "on": summary(p[p.on]), "reference": summary(p[~p.on]),
            "geometric_support": {"scans": int((width > 0).sum()),
                                  "stars": int(a.loc[width > 0, "hip"].nunique()),
                                  "mean_band_fraction": float(width.mean()/650e6)},
            "outside_two_bands": summary(p[~busy]),
            "both_vetoed": int(((exact.veto_b <= VETO) & (exact.veto_g <= VETO)).sum()),
            "one_vetoed": int(((exact.veto_b <= VETO) ^ (exact.veto_g <= VETO)).sum()),
            "total": {k: int(stats[k].sum()) for k in ["rows", "band", "b", "g", "clean_b", "clean_g"]},
            "translated_matches_in_two_bands": int((busy & p.passed & (p.bin != 0)).sum()),
            "translated_matches": int((p.passed & (p.bin != 0)).sum())}
    print("Clean shifted pairs in bands:", info["translated_matches_in_two_bands"],
          "/", info["translated_matches"])
    print("One or both vetoed:", info["one_vetoed"], info["both_vetoed"])
    (ROOT / "summary.json").write_text(json.dumps(info, indent=2)+"\n")


if __name__ == "__main__":
    main()
