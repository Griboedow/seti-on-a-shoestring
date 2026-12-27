"""One opportunity per star and exposure. Freeze before opening TESS fluxes."""

import hashlib
import warnings

import numpy as np
import pandas as pd
from ground import RAD, SCALE, btjd, cut_path, windows
from inventory import ROOT, xyz
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

DEPTHS = [0, 12, 25, 40]


def chord(seconds):
    return 2 * np.sin(0.5 * seconds * RAD)


def adjacent(s, star, epoch, flux, error, n_exp):
    """Eligible comparisons only. Indices address the compact flux array."""
    units = xyz(s.ra, s.dec)
    oid = s.oid.to_numpy()
    isolated = s.iso.to_numpy()[star]
    near = np.full((len(star), 12), len(star), dtype="i4")
    for day in range(n_exp):
        q = np.flatnonzero(epoch == day)
        q = q[np.argsort(oid[star[q]])]
        test = q[isolated[q]]
        if not len(test):
            continue
        tree = cKDTree(units[star[q]])
        d, js = tree.query(units[star[test]], k=13, distance_upper_bound=chord(360))
        other = np.r_[q, len(star)][js]
        d[other == test[:, None]] = np.inf
        pick = np.argsort(d, kind="stable")[:, :12]
        result = np.take_along_axis(other, pick, axis=1)
        result[~np.isfinite(np.take_along_axis(d, pick, axis=1))] = len(star)
        near[test] = result
    return near[isolated]


def score(s, star, epoch, flux, error, expids):
    """Evaluate every candidate, including the ones without enough controls."""
    i = np.flatnonzero(s.iso.to_numpy()[star])
    refs = adjacent(s, star, epoch, flux, error, len(expids))
    scatter = s.scatter.to_numpy()[star]
    noise = np.hypot(scatter, SCALE * flux * error)
    f = np.r_[flux, np.nan][refs]
    e = np.r_[noise, np.nan][refs]
    n = np.isfinite(f).sum(axis=1)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        med = np.nanmedian(f, axis=1)
        mad = 1.4826 * np.nanmedian(abs(f - med[:, None]), axis=1)
        se = np.sqrt(np.pi / 2) * np.maximum(mad, np.nanmedian(e, axis=1)) / np.sqrt(n.clip(1))
    low = (f <= 0.90).sum(axis=1)
    near = n >= 5
    support = near & (abs(med - 1) <= 0.04) & (mad <= 0.04) & (low <= 1)
    result = pd.DataFrame(
        {
            "oid": s.oid.to_numpy()[star[i]],
            "expid": expids[epoch[i]],
            "flux": flux[i],
            "magerr": error[i],
            "scatter": scatter[i],
            "nref": n,
            "median": med,
            "mad": mad,
            "nlow": low,
            "se": se,
            "enough": near,
            "support": support,
            "raw_down": flux[i] <= 0.88,
            "raw_up": flux[i] >= 1.12,
        }
    )
    for loss in DEPTHS:
        trial = flux[i] * (1 - loss / 100)
        sigma = np.sqrt(scatter[i] ** 2 + (SCALE * trial * error[i]) ** 2 + se**2)
        z = (med - trial) / sigma
        ratio = trial / med
        result[f"pass{loss}"] = support & (trial <= 0.88) & (ratio <= 0.88) & (z >= 5)
        if loss == 0:
            result["loss"] = 1 - ratio
            result["z"] = z
            result["mirror"] = support & (trial >= 1.12) & (ratio >= 1.12) & (z <= -5)
    return result, refs


def aliases(stars):
    """Unify near-coincident positions for the recurrence veto."""
    m = len(stars)
    pairs = cKDTree(xyz(stars.ra, stars.dec)).query_pairs(chord(1), output_type="ndarray")
    graph = coo_matrix((np.ones(len(pairs)), pairs.T), shape=(m, m))
    _n, idx = connected_components(graph, directed=False)
    return idx


def reduction(queue, cross):
    stats, coverage, stars, inputs = [], [], [], []
    for r in queue.itertuples():
        with np.load(cut_path(r.Index)) as a:
            z = windows(r, cross)
            s = pd.DataFrame(a["star"])
            stats.append(pd.DataFrame(a["census"]).assign(q=r.Index))
            coverage.append(pd.DataFrame(a["counts"]).assign(q=r.Index))
            assert np.array_equal(a["counts"]["expid"], z.expid)
            t = s.loc[s.iso].drop(columns="iso").assign(q=r.Index)
            stars.append(t)
            d, _ = score(
                s,
                a["i"],
                a["j"],
                a["flux"].astype(float),
                a["error"].astype(float),
                z.expid.to_numpy(),
            )
            assert len(d) == a["counts"]["eligible"].sum()
            inputs.append(d.assign(q=r.Index))
    stats, coverage, stars, d = [
        pd.concat(a, ignore_index=True) for a in (stats, coverage, stars, inputs)
    ]
    assert not stars.oid.duplicated().any()
    assert not d.duplicated(["oid", "expid"]).any()
    stars["sky"] = aliases(stars)
    d["sky"] = d.oid.map(stars.set_index("oid").sky)
    stars["measured"] = stars.oid.isin(d.oid)
    stars["supported"] = stars.oid.isin(d.loc[d.support, "oid"])
    for k in ("measured", "supported"):
        stats[k] = stars.groupby("q")[k].sum().reindex(stats.q).values
    counts = d.groupby("sky").pass0.transform("sum")
    d["other_loss"] = counts > d.pass0.astype(int)
    d["single"] = d.pass0 & ~d.other_loss
    d["mirror_single"] = d.mirror & (d.groupby("sky").mirror.transform("sum") == 1)
    for k in DEPTHS[1:]:
        d[f"alone{k}"] = d[f"pass{k}"] & ~d.other_loss
    keys = ["q", "expid"]
    totals = d.groupby(keys)[list(d.select_dtypes("bool").columns)].sum()
    merged = coverage.merge(totals.reset_index(), on=keys, how="left")
    for k in totals.columns:
        merged[k] = merged[k].fillna(0).astype(int)
    return stats, merged, stars, d


def select(d, stars, cross):
    """Distinct exposures and skies. No picks from repeat losses."""
    good = d.single
    diag = d.support & ~d.other_loss & ~good & (d.loss > 0) & (d.flux < 1)
    pool = d.loc[good | diag].sort_values(["single", "z", "oid"], ascending=[False, False, True])
    s = stars.set_index("oid")
    vectors = xyz(s.ra, s.dec)
    indices = dict(zip(s.index, range(len(s))))
    take, pos, exp = [], [], set()
    for r in pool.itertuples():
        if len(take) >= 72 or (not r.single and len(take) >= 24):
            break
        v = vectors[indices[r.oid]]
        if r.expid in exp or any(np.linalg.norm(v - u) <= chord(30) for u in pos):
            continue
        take.append(r.Index)
        pos.append(v)
        exp.add(r.expid)
    selection = d.loc[take].copy()
    selection.insert(0, "rank", range(1, len(selection) + 1))
    selection["primary"] = selection.single
    fields = [
        "field",
        "rcid",
        "expid",
        "obsjd",
        "sector",
        "camera",
        "ccd",
        "infobits",
        "seeing",
        "maglimit",
    ]
    table = selection.merge(
        stars[["q", "oid", "ra", "dec", "mag", "n_clean", "n_all", "field", "rcid"]]
    )
    table = table.merge(cross[fields])
    table["btjd"] = btjd(table.obsjd.to_numpy(), table.ra.to_numpy(), table.dec.to_numpy())
    return table[
        [
            "rank",
            "primary",
            "q",
            "oid",
            "sky",
            "ra",
            "dec",
            "mag",
            "scatter",
            "n_clean",
            "n_all",
            "flux",
            "magerr",
            "nref",
            "median",
            "mad",
            "nlow",
            "se",
            "loss",
            "z",
            *fields,
            "btjd",
        ]
    ]


def retain(d, table, queue, stars):
    # All raw threshold crossings, nominations and one ordinary sample
    # per nonempty quadrant-exposure. Preserve control-level inputs for replay.
    keep = d.raw_down | d.raw_up | ~d.duplicated(["q", "expid"])
    keep |= d.set_index(["oid", "expid"]).index.isin(table.set_index(["oid", "expid"]).index)
    columns = ["q", "oid", "expid", "sky", "flux", "magerr", "scatter", "other_loss"]
    events = d.loc[keep, columns].copy()
    coordinates = stars.set_index("oid")
    for key in ("ra", "dec"):
        events[key] = events.oid.map(coordinates[key])
    out = {"events": events.to_records(index=False)}
    rows = []
    for r in queue.itertuples():
        with np.load(cut_path(r.Index)) as a:
            stars = pd.DataFrame(a["star"])
            i = a["i"]
            refs = adjacent(stars, i, a["j"], a["flux"], a["error"], len(a["counts"]))
            refs = refs[keep[d.q == r.Index].to_numpy()]
            controls = np.empty(
                refs.shape,
                dtype=[
                    ("oid", "i8"),
                    ("flux", "f4"),
                    ("magerr", "f4"),
                    ("scatter", "f8"),
                    ("arcsec", "f4"),
                ],
            )
            controls["oid"] = np.r_[a["star"]["oid"][i], 0][refs]
            for key, source in [
                ("flux", a["flux"]),
                ("magerr", a["error"]),
                ("scatter", a["star"]["scatter"][i]),
            ]:
                controls[key] = np.r_[source, np.nan][refs]
            direction = xyz(stars.ra, stars.dec)[i]
            origin = direction[a["star"]["iso"][i]][keep[d.q == r.Index].to_numpy()]
            points = np.vstack((direction, [np.nan] * 3))[refs]
            arc = np.linalg.norm(points - origin[:, None, :], axis=2)
            controls["arcsec"] = 2 * np.arcsin(arc / 2) / RAD
            rows.append(controls)
    out["neighbors"] = np.concatenate(rows)
    np.savez_compressed(ROOT / "inspection.npz", **out)


def main():
    queue = pd.read_csv(ROOT / "queue.csv")
    cross = pd.read_csv(ROOT / "crossings.csv")
    stats, coverage, stars, d = reduction(queue, cross)
    stars = stars.merge(queue[["field", "rcid"]].assign(q=queue.index))
    table = select(d, stars, cross)
    retain(d, table, queue, stars)
    sky = stars.groupby("sky").agg(
        n_oid=("oid", "size"), any_data=("measured", "max"), any_support=("supported", "max")
    )
    counts = {
        "sky": len(sky),
        "measured": sky.any_data.sum(),
        "supported": sky.any_support.sum(),
        "down_sources": d[d.pass0].sky.nunique(),
        "up_sources": d[d.mirror].sky.nunique(),
        "single_exposures": d[d.single].expid.nunique(),
        "nominated": table.primary.sum(),
    }
    summary = pd.DataFrame([counts])
    for name, obj in [
        ("census", stats),
        ("exposures", coverage),
        ("sky", summary),
        ("nominations", table),
    ]:
        path = ROOT / (name + ".csv")
        text = obj.to_csv(index=False, float_format="%.15g")
        if name == "nominations" and path.exists():
            assert path.read_text() == text, "Nominations changed"
        else:
            path.write_text(text)
    print(summary.to_string(index=False))
    print(coverage.drop(columns=["expid", "q", "max_delta"]).sum())
    print("sha256", hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
