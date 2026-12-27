"""Enumerate supported Palomar pairs, including the sign-inverted search."""

import sys

import numpy as np
import pandas as pd
from reduce import RAD, ROOT, SCR, Time, get_body_barycentric, queue, xyz
from scipy.spatial import cKDTree


def btjd(t, unit):
    epoch = Time(t, format="mjd", scale="utc")
    sun = get_body_barycentric("sun", epoch).xyz.to_value("au").T
    return epoch.tdb.jd - 2457000 + np.sum(sun * unit, axis=1) * 499.00478384 / 86400


def nights(q, adjacent=False):
    with np.load(SCR / f"p{q}.npz") as a:
        s = pd.DataFrame(a["star"])
        census = pd.DataFrame(a["census"]).iloc[0].to_dict()
        b = pd.DataFrame(
            {
                k: a[k]
                for k in (
                    "i",
                    "sector",
                    "hmjd",
                    "flux",
                    "error",
                    "nref",
                    "median",
                    "mad",
                )
            }
        )
    if adjacent:
        nom = pd.read_csv(ROOT / "nominations.csv")
        sep, _ = cKDTree(xyz(nom.ra, nom.dec)).query(xyz(s.ra, s.dec))
        keep = sep > 600 * RAD
        b = b[keep[b.i.values]]
        census["included"] = int((s.iso & keep).sum())
        census["included_points"] = len(b)
    else:
        census["included"] = census["isolated"]
    b["day"] = np.floor(b.hmjd)
    d = b.groupby(["i", "sector", "day"], as_index=False).median()
    d["group"] = d.groupby(["i", "sector"]).ngroup()
    d["oid"] = s.oid.values[d.i]
    return s, d, census


def pairs(d, adjacent=False):
    a, b = (0.75, 1.75) if adjacent else (2.0, 7.0)
    t = d.hmjd.values
    f = d.flux.values
    g = d.group.values
    # Number of distinct UTC dates in a seven-day interval is at most eight.
    ii, jj, high, low = [], [], [], []
    for k in range(1, 8):
        i = np.arange(len(t) - k)
        j = i + k
        ok = (g[i] == g[j]) & (t[j] - t[i] >= a) & (t[j] - t[i] <= b)
        i, j = i[ok], j[ok]
        ii.append(i)
        jj.append(j)
        mx, mn = np.full(len(i), -np.inf), np.full(len(i), np.inf)
        for h in range(1, k):
            mx = np.maximum(mx, f[i + h])
            mn = np.minimum(mn, f[i + h])
        high.append(mx)
        low.append(mn)
    return tuple(np.concatenate(a) for a in (ii, jj, high, low))


def flanks(d, i, j, beg=None, end=None):
    t, f, g = d.hmjd.values, d.flux.values, d.group.values
    offset = 2000 * g
    key = offset + t
    stable = np.r_[-np.inf, key[abs(f - 1) <= 0.06], np.inf]
    if beg is None:
        beg, end = key[i], key[j]
    else:
        beg, end = offset[i] + beg, offset[i] + end
    prev = stable[np.searchsorted(stable, beg, side="left") - 1]
    nxt = stable[np.searchsorted(stable, end, side="right")]
    return (key[i] - prev <= 20) & (nxt - key[j] <= 20)


def candidates(q, adjacent=False):
    s, d, count = nights(q, adjacent)
    t, f, e, g, o = (
        d.hmjd.values,
        d.flux.values,
        d.error.values,
        d.group.values,
        d.oid.values,
    )
    i, j, high, low = pairs(d, adjacent)
    supported = flanks(d, i, j)
    count.update(
        nights=len(d),
        seasons=1 + int(g[-1]),
        pairs=len(i),
        bracketed=int(supported.sum()),
        tested_oids=len(np.unique(o[i[supported]])),
        tested_seasons=len(np.unique(g[i[supported]])),
    )
    both = []
    for sign, label in [(1, "dip"), (-1, "rise")]:
        depth = sign * (1 - f)
        z = np.minimum(depth[i] / e[i], depth[j] / e[j])
        min_depth = np.minimum(depth[i], depth[j])
        ok = (
            supported
            & (min_depth > 0)
            & ((high <= 0.95) if sign == 1 else (low >= 1.05))
        )
        hit = ok & (min_depth >= 0.08) & (z >= 3)
        raw = supported & (min_depth >= 0.08) & (z >= 3)
        count[label + "_raw"] = int(raw.sum())
        count[label] = int(hit.sum())
        count[label + "_oids"] = len(np.unique(o[i[hit]]))
        idx = np.flatnonzero(raw)
        if sign == 1:
            diag = np.flatnonzero(ok & ~hit)
            idx = np.r_[idx, diag[np.argsort(-z[diag], kind="stable")[:30]]]
        l, r = i[idx], j[idx]
        rows = s.iloc[d.i.values[l]][
            ["oid", "ra", "dec", "mag", "scatter"]
        ].reset_index(drop=True)
        both.append(
            rows.assign(
                q=q,
                sector=d.sector.values[l],
                kind=label,
                primary=hit[idx],
                broken=~ok[idx],
                t1=t[l],
                t2=t[r],
                depth1=depth[l],
                depth2=depth[r],
                z=z[idx],
                span_h=24 * (t[r] - t[l]),
            )
        )
    ans = pd.concat(both, ignore_index=True)
    return count, ans


def write(tab, name):
    tab.to_csv(ROOT / (name + ".csv"), index=False, float_format="%.14g")


def main():
    adjacent = "--adjacent" in sys.argv
    prefix = "short_" if adjacent else ""
    rows = []
    tables = []
    for q in queue().index:
        count, d = candidates(q, adjacent)
        rows.append(count)
        tables.append(d)
    census = pd.DataFrame(rows)
    print(census.sum())
    write(census, prefix + "coverage")
    hits = pd.concat(tables, ignore_index=True).sort_values(
        ["primary", "z", "oid", "t1", "t2"], ascending=[False, False, True, True, True]
    )
    chosen = []
    vectors = []
    for row in hits[(hits.kind == "dip") & ~hits.broken].itertuples(index=False):
        if adjacent and (len(chosen) >= 8 or not row.primary):
            break
        if len(chosen) >= 12 or (not row.primary and len(chosen) >= 6):
            break
        u = xyz(row.ra, row.dec)[0]
        if any(np.linalg.norm(u - v) < 30 * RAD for v in vectors):
            continue
        vectors.append(u)
        fields = row._asdict()
        del fields["broken"]
        chosen.append(fields)
    nom = pd.DataFrame(chosen, columns=hits.drop(columns="broken").columns)
    nom.insert(0, "rank", np.arange(1, len(nom) + 1) + (6 if adjacent else 0))
    for k in [1, 2]:
        nom[f"btjd{k}"] = (
            btjd(nom[f"t{k}"].values, np.array(vectors)) if vectors else []
        )
    print(nom.to_string(index=False))
    write(nom, prefix + "nominations")
    keep = hits[hits.primary | hits.broken | hits.oid.isin(nom.oid)]
    write(keep, prefix + "signals")
    blocks = []
    for q, part in keep.groupby("q"):
        _s, d, _ = nights(q)
        b = d.merge(part[["oid", "sector"]].drop_duplicates(), on=["oid", "sector"])
        blocks.append(b.drop(columns=["i", "group"]).assign(q=q))
    if blocks:
        write(pd.concat(blocks, ignore_index=True), prefix + "nights")


if __name__ == "__main__":
    main()
