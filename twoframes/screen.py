"""Simultaneous Doppler pairs, translated spacings, and per-line direction checks."""
import json

import numpy as np
import pandas as pd

from sky import ROOT, CACHE, NET, scans


DX = 30.
LIMIT = 512
WINDOW = DX*(LIMIT+.5)
OFFSETS = np.arange(-LIMIT, LIMIT+1)
RATE_ERR = .018
VETO = 600
MIN_RATE = .025
CH = np.array([2.83550341845, 2.79396772385])
STEP = CH / (16*np.array([17.986224128, 18.253611008]))


def geometry():
    a = pd.read_csv(CACHE / "geometry.csv", index_col="scan")
    refs = {int(k): np.array(v, int) for k, v in json.loads(
        (CACHE / "references.json").read_text()).items()}
    return a, refs


def archive(m):
    n = m.stop.iloc[-1]
    f, d, z = (np.empty(n, dtype=kind) for kind in (np.int32, np.float32, np.float32))
    for row in pd.read_csv(NET / "blocks.csv").itertuples():
        with np.load(NET / "reduced" / row.block) as a:
            assert row.record_sha256 == a["sha256"].item() and row.first_row == a["start"]
            sl = slice(row.first_row, row.first_row + row.rows)
            f[sl], d[sl], z[sl] = a["freq"], a["drift"], a["snr"]
    assert np.isfinite(d).all() and np.isfinite(z).all()
    for _, q in m[m.duplicate].groupby("mjd"):
        i, j = (slice(x.start, x.stop) for x in q.itertuples())
        assert all(np.array_equal(v[i], v[j]) for v in (f, d, z))
    return f, d, z


def band(f, pad=0):
    return (((f >= 1.10e9+pad) & (f < 1.20e9-pad)) |
            ((f >= 1.35e9+pad) & (f < 1.90e9-pad)))


def nearest(sorted_freq, values):
    if not len(sorted_freq):
        return np.full_like(values, np.inf, dtype=float)
    j = np.searchsorted(sorted_freq, values)
    return np.minimum(abs(sorted_freq[np.maximum(j-1, 0)] - values),
                      abs(sorted_freq[np.minimum(j, len(sorted_freq)-1)] - values))


def reference_values(m, freq, other):
    return np.sort(np.concatenate([freq[s:t] for s, t in zip(m.start.values[other], m.stop.values[other])]))


def mode(d):
    v = np.unique(d[d != 0].astype(float))
    if not len(v):
        return -1
    dist = np.abs(v[None, :] - np.rint(v[None, :]/STEP[:, None])*STEP[:, None])
    assert np.max(dist.min(axis=0)) < 1e-5
    return int(np.argmin(np.median(dist, axis=1)))


def rates(r, f):
    return f*r.dB/r.B, f*r.dG/r.G


def options(r, f, d, sn):
    usable = band(f) & (sn >= 25)
    db, dg = rates(r, f)
    b = usable & (np.abs(d-db) <= RATE_ERR)
    g = usable & (np.abs(d-dg) <= RATE_ERR)
    partner = f * (r.G/r.B)
    b &= band(partner, 16_000) & (abs(partner-f) >= 20_000)
    return usable, b, g


def assignments(r, f, b, g):
    """All compatible ordered pairs in the target bin and its 1,024 neighbours."""
    i, j = np.flatnonzero(b), np.flatnonzero(g)
    j = j[np.argsort(f[j])]
    x, y = f[i]/r.B, f[j]/r.G
    lo, hi = np.searchsorted(y, (x-WINDOW, x+WINDOW))
    n = hi-lo
    ib = np.repeat(i, n)
    ig = j[np.arange(n.sum()) + np.repeat(lo-np.cumsum(n)+n, n)]
    ok = np.maximum(abs(f[ib]*r.dB/r.B), abs(f[ig]*r.dG/r.G)) >= MIN_RATE
    ib, ig = ib[ok], ig[ok]
    err = f[ig]/r.G-f[ib]/r.B
    bins = np.floor(err/DX + .5).astype(int)
    assert np.all(abs(bins) <= LIMIT) and np.all(ib != ig)
    return ib, ig, err, bins


def screen(a, refs, m, arrays):
    freq, drift, snr = arrays
    records, summaries = [], []
    for r in a.itertuples():
        k = r.Index
        sl = slice(r.start, r.stop)
        f, d, z = (x[sl].astype(float) for x in arrays)
        usable, b, g = options(r, f, d, z)
        ib, ig, delta, bins = assignments(r, f, b, g)
        off = reference_values(m, freq, refs[k])
        distance = np.zeros(len(f))
        distance[b | g] = nearest(off, f[b | g])
        good = distance > VETO
        passed = good[ib] & good[ig]
        summaries.append(dict(scan=k, hip=r.hip, on=r.on, mode=mode(d), rows=len(f), band=usable.sum(),
                              b=b.sum(), g=g.sum(), clean_b=(b & good).sum(), clean_g=(g & good).sum(),
                              pre=(bins == 0).sum(), post=((bins == 0) & passed).sum()))
        if not len(ib):
            continue
        records.append(pd.DataFrame(dict(scan=k, hip=r.hip, on=r.on, bin=bins, delta=delta,
                                         ib=r.start+ib, ig=r.start+ig, veto_b=distance[ib],
                                         veto_g=distance[ig], passed=passed)))
    result = pd.concat(records, ignore_index=True)
    for col in ["b", "g"]:
        ix = result["i"+col].to_numpy()
        result[col], result["d"+col], result["sn"+col] = freq[ix], drift[ix], snr[ix]
    counters = pd.DataFrame(summaries).set_index("scan")
    return result, counters


def shifted(q):
    def counts(t, key):
        out = t.groupby("bin").agg(stars=("hip", "nunique"), scans=("scan", "nunique"),
                                   pairs=("scan", "size"))
        return out.reindex(OFFSETS, fill_value=0).add_prefix(key+"_")
    return pd.concat([counts(q, "before"), counts(q[q.passed], "after")], axis=1)


def predict(openers, a, arrays, m, refs):
    rows = []
    for pair in openers.itertuples():
        prv = a.loc[pair.scan]
        f0 = (pair.b/prv.B + pair.g/prv.G)/2
        visits = a[(a.hip == pair.hip) & (a.index != pair.scan)]
        for r in visits.itertuples():
            sl = slice(r.start, r.stop)
            f, d, sn = (x[sl].astype(float) for x in arrays)
            _, b, g = options(r, f, d, sn)
            off = reference_values(m, arrays[0], refs[r.Index])
            fb, fg = f0*r.B, f0*r.G
            db, dg = rates(r, f)
            x = b & (abs(f-fb) <= 15)
            y = g & (abs(f-fg) <= 15)
            # Slopes and direction checks apply even if the second tone is missing.
            clean_b = x & (nearest(off, f) > VETO)
            clean_g = y & (nearest(off, f) > VETO)
            ok = clean_b.any() and clean_g.any() and max(abs(db[clean_b]).max(),
                                                          abs(dg[clean_g]).max()) >= MIN_RATE
            rows.append(dict(scan=pair.scan, ib=pair.ib, ig=pair.ig, hip=pair.hip,
                             other=r.Index, days=r.mjd-prv.mjd, f0=f0, pred_b=fb, pred_g=fg,
                             nearby_b=x.sum(), nearby_g=y.sum(), clean_b=clean_b.sum(),
                             clean_g=clean_g.sum(), recurrence=ok))
    return pd.DataFrame(rows)


def main():
    a, refs = geometry()
    m = scans()
    arrays = archive(m)
    print("Verified archive lengths and repeated scans.", flush=True)
    result, counters = screen(a, refs, m, arrays)
    counts = shifted(result)
    exact = result[result.bin == 0].copy()
    rates_at_scan = a.loc[exact.scan].reset_index(drop=True)
    B, G, dB, dG = (rates_at_scan[k].to_numpy() for k in ("B", "G", "dB", "dG"))
    exact["mjd_utc"] = rates_at_scan.mjd.to_numpy()
    exact["comparisons"] = rates_at_scan.nref.to_numpy()
    exact["pred_g"] = exact.b * (G/B)
    exact["pred_db"] = (exact.b * (dB/B)).round(9)
    exact["pred_dg"] = (exact.g * (dG/G)).round(9)
    surviving = exact[exact.passed]
    repeats = predict(surviving, a, arrays, m, refs)
    print(counters.sum().to_string(), "\nmodes:", counters["mode"].value_counts().to_dict())
    print("Pairs in all bins", len(result), "clean", result.passed.sum())
    print("Central bin:", counts.loc[0].to_dict(), "excess rank",
          (counts.after_stars >= counts.loc[0].after_stars).mean())
    print("Other bins:", counts.drop(0).describe().to_string())
    print("Confirmations", len(repeats), repeats.recurrence.sum() if len(repeats) else 0)
    print(surviving.head(8).to_string(index=False))
    counters.to_csv(CACHE/"counts.csv", lineterminator="\n")
    result.to_csv(CACHE/"pairs.csv", index=False, lineterminator="\n", float_format="%.12g")
    counts.to_csv(ROOT/"translations.csv", lineterminator="\n")
    exact.to_csv(ROOT/"central.csv", index=False, lineterminator="\n", float_format="%.13g")
    surviving.to_csv(ROOT/"survivors.csv", index=False, lineterminator="\n", float_format="%.13g")
    if len(repeats):
        repeats.to_csv(ROOT/"repeats.csv", index=False, lineterminator="\n", float_format="%.12g")


if __name__ == "__main__":
    main()
