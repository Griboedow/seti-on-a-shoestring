"""Offline cross-check using only the reported bins and earlier DR24 tables."""

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "isolated/kepler"


def close(a, b, tol=1.0e-7):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol, equal_nan=True)


def med(v):
    u = np.sort(v, axis=-1)
    n = np.isfinite(u).sum(axis=-1)
    idx = np.stack([np.maximum(0, (n - 1) // 2), n // 2], axis=-1)
    return np.take_along_axis(u, idx, axis=-1).mean(axis=-1)


def stars():
    files = pd.read_csv(HERE / "archive.csv")
    t = pd.read_csv(HERE / "targets.csv")
    catalog = pd.read_csv(OLD / "k2_files.csv.gz").query("campaign==17")
    rank = pd.read_csv(OLD / "scheduled.csv.gz").query("campaign==17").epic.value_counts()
    catalog["visits"] = catalog.epic.map(rank)
    catalog["cache"] = catalog.sha256.notna()
    order = catalog.sort_values(["cache", "visits", "epic"], ascending=[False, False, True])
    assert len(catalog) == 2798 and len(files) == 604
    assert np.array_equal(order.epic.iloc[: len(files)], files.epic)
    assert files.cached.sum() == 207 and files.status.str.startswith("HTTPError 503").sum() == 6
    assert t.crowd.min() >= 0.95 and t.kp.between(12.8, 16).all() and t.cdpp.max() <= 1200
    assert set(files[files.status == "ok"].epic) == set(t.epic)
    assert t.epic.is_unique and t.known.equals(
        t.epic.isin(pd.read_csv(HERE / "crossfield.csv").epic)
    )
    z = np.load(HERE / "bins.npz")
    arr = z["curves"].astype(float)
    assert np.array_equal(t.epic, z["epic"])
    close(z["bkjd"], 3346.5 + np.arange(269) / 4)
    cnt = z["counts"]
    close(cnt.sum(axis=1), t.cadences)
    close((cnt >= 6).sum(axis=1), t.bins)
    for k, name in enumerate(["sap", "pdc"]):
        x = arr[:, k]
        assert np.array_equal(np.isfinite(x), cnt >= 6)
        close(1.4826 * med(abs(x - med(x)[:, None])), t[name + "_scatter"])
    yes = (t.bins >= 160) & (t.sap_scatter <= 0.02) & (t.pdc_scatter <= 0.01)
    assert np.array_equal(t.quiet, yes) and np.array_equal(t.eligible, yes & ~t.known)
    return t[t.eligible].reset_index(drop=True), arr[t.eligible]


def exposures(d):
    v = pd.read_csv(OLD / "visits.csv.gz")
    v = v[(v.campaign == 17) & v.epic.isin(d.epic)]
    assert (
        v.groupby("state").size().to_dict()
        == pd.read_csv(HERE / "visit_flow.csv").set_index("state").rows.to_dict()
    )
    a = v[v.state == "used"].merge(
        pd.read_csv(OLD / "detections.csv.gz"), on=["epic", "campaign", "oid", "hmjd"]
    )
    ref = pd.read_csv(OLD / "objects.csv.gz").set_index("oid")
    a["ratio"] = np.exp(np.log(10) * 0.4 * (a.oid.map(ref["median"]) - a.mag))
    a["err_f"] = np.maximum(
        a.oid.map(ref.sigma).clip(lower=0.01), np.log(10) * 0.4 * a.ratio * a.err
    )
    a["day"] = np.floor(
        a.pid.map(pd.read_csv(OLD / "frames.csv.gz").set_index("pid").obsjd) - 2400001
    ).astype(int)
    a["row"] = a.epic.map(dict(zip(d.epic, d.index)))
    assert len(a) == (v.state == "used").sum()
    return a


def windows(a, w):
    j = np.arange(269 - w - 24 + 1)
    n = np.moveaxis(np.lib.stride_tricks.sliding_window_view(a, 12, axis=1), 2, -1)
    return (
        n[:, j],
        np.lib.stride_tricks.sliding_window_view(a, w, axis=1)[:, j + 12],
        n[:, j + 12 + w],
    )


def phot(data, sign):
    b, x, a = data
    baseline = (np.minimum if sign == 1 else np.maximum)(med(b), med(a))
    return sign * (baseline[:, :, None] - x) / baseline[:, :, None]


def index_ground(a, w, num):
    parts = []
    u = (a.bkjd.to_numpy() - 3349.5) * 4
    for ix in range(num):
        keep = (u >= ix) & (u < ix + w)
        p = a.loc[keep, ["ratio", "err_f", "day", "row"]].copy()
        p["start"] = ix
        parts.append(p)
    return pd.concat(parts, ignore_index=True)


def recovery(g, valid, hit, depth, goal, stable):
    q = g[valid[g.row, g.start]].copy()
    q["loss"] = 1 - q.ratio * (1 - goal.depth)
    q["signed"] = q.loss / q.err_f
    n = q.groupby(["row", "start", "day"]).signed.median().reset_index()
    nights = n.groupby(["row", "start"]).size()
    good = n[n.signed >= 3].groupby(["row", "start"]).size()
    agg = q.groupby(["row", "start"])[["loss", "signed"]].median()
    i, j = (agg.index.get_level_values(s).values for s in ["row", "start"])
    agree = (
        (agg.loss >= depth[i, j] / 2)
        & (agg.loss <= depth[i, j] * 2)
        & (agg.signed >= 3)
        & hit[i, j]
    )
    strong = agree & (good.reindex(agg.index, fill_value=0) >= 2)
    by_day = q.groupby(["row", "start", "day"])[["loss", "signed"]].median()
    supported = ((by_day.loss >= 0.05) & (by_day.signed >= 3)).groupby(level=[0, 1]).sum()
    candidate = (supported >= 2) & (agg.loss >= 0.05)
    reverse = candidate & stable[i, j] & (depth[i, j] >= 0.5 * agg.loss)
    close([candidate.sum(), reverse.sum()], [goal.reverse_trial, goal.reverse_pass])
    close(
        [
            valid.size,
            valid.sum(),
            hit.sum(),
            len(agg),
            (nights >= 2).sum(),
            hit[i, j].sum(),
            agree.sum(),
            strong.sum(),
        ],
        [
            goal.possible,
            goal.covered,
            goal.k2,
            goal.ground,
            goal.two_nights,
            goal.k2_with_ground,
            goal.provisional,
            goal.strong,
        ],
    )


def check_search(d, x, a):
    flow = pd.read_csv(HERE / "flow.csv")
    complete = pd.read_csv(HERE / "recovery.csv")
    diagnostic = pd.read_csv(HERE / "diagnostics.csv")
    winners = {}
    sustained = {}
    for w in [8, 12, 20]:
        raw = windows(x[:, 0], w)
        cc = windows(x[:, 1], w)
        valid = np.logical_and.reduce(
            [np.isfinite(u).sum(axis=-1) >= 0.75 * u.shape[2] for u in raw]
        )
        g = index_ground(a, w, valid.shape[1])
        for sign in [1, -1]:
            sap = phot(raw, sign)
            corr = med(phot(cc, sign))
            center = med(sap)
            bad = valid & (center >= 0.02)
            n = valid.sum(axis=0) - valid.astype(int)
            lost = bad.sum(axis=0) - bad.astype(int)
            veto = (n >= 20) & (lost >= 0.05 * n)
            scale = np.maximum(0.002, d.sap_scatter.to_numpy())[:, None]
            edges = np.minimum(med(sap[:, :, : w // 2]), med(sap[:, :, w // 2 :]))
            for probe in diagnostic[
                (diagnostic.days == w / 4) & (diagnostic.sign == sign)
            ].itertuples():
                i = d.index[d.epic == probe.epic].item()
                j = round((probe.start - 3349.5) * 4)
                assert valid[i, j] and veto[i, j] == probe.veto
                close(
                    [
                        center[i, j],
                        center[i, j] / scale[i, 0],
                        edges[i, j],
                        corr[i, j],
                        n[i, j],
                        lost[i, j],
                    ],
                    [
                        probe.loss,
                        probe.score,
                        probe.edge,
                        probe.corrected,
                        probe.peers,
                        probe.peers_hit,
                    ],
                )
                end = j + 12 + w
                shifts = []
                for k in (2, 3):
                    y = x[i, k]
                    shifts.append(
                        np.nanmedian(y[j + 12 : end])
                        - np.nanmedian(np.r_[y[j : j + 12], y[end : end + 12]])
                    )
                close([*shifts, np.hypot(*shifts)], [probe.dx, probe.dy, probe.offset])
            tests = complete[complete.days == w / 4]
            for t in tests.itertuples():
                if sign < 0 and t.depth > 0:
                    continue
                flux = 1 - t.depth
                depth = 1 - (1 - center) * flux
                bright = valid & (depth >= 0.03) & (depth >= 5 * scale)
                stable = (edges * flux + t.depth >= 0.5 * depth) & (
                    (sap * flux + t.depth >= 0.5 * depth[:, :, None]).sum(axis=2) >= 0.75 * w
                )
                dual = bright & stable & (corr * flux + t.depth >= 0.4 * depth)
                hit = dual & ~veto
                if sign > 0:
                    recovery(g, valid, hit, depth, t, stable)
                if t.depth == 0:
                    if sign == 1:
                        for i, j in zip(*np.nonzero(bright & stable)):
                            sustained[d.epic[i], 3349.5 + j / 4, w / 4] = depth[i, j]
                    entry = flow[(flow.days == w / 4) & (flow.sign == sign)].iloc[0]
                    close(
                        [
                            valid.size,
                            valid.sum(),
                            bright.sum(),
                            (bright & stable).sum(),
                            dual.sum(),
                            hit.sum(),
                            hit.any(axis=1).sum(),
                        ],
                        [
                            entry.opportunities,
                            entry.covered,
                            entry.deep,
                            entry.persistent,
                            entry.both,
                            entry.kept,
                            entry.affected,
                        ],
                    )
                    for i, j in zip(*np.nonzero(hit)):
                        winners.setdefault((d.epic[i], sign), []).append(
                            (float(depth[i, j]), 3349.5 + j / 4, w / 4, i, j)
                        )
    noms = pd.read_csv(HERE / "nominations.csv")
    assert len(noms) == len(winners)
    for r in noms.itertuples():
        rows = winners[r.epic, r.sign]
        peak, start, days, i, j = max(rows, key=lambda t: t[0])
        close([r.loss, r.start, r.days, r.boxes], [peak, start, days, len(rows)])
        assert any(z[1] >= start + days or z[1] + z[2] <= start for z in rows) == r.disjoint
        drift = []
        for k in (2, 3):
            y = x[i, k]
            end = j + 12 + int(days * 4)
            drift.append(
                np.nanmedian(y[j + 12 : end])
                - np.nanmedian(np.r_[y[j : j + 12], y[end : end + 12]])
            )
        close([*drift, np.hypot(*drift)], [r.dx, r.dy, r.offset])
    rejections(sustained, a)
    return noms


def outcomes(noms, a):
    out = pd.read_csv(HERE / "timing.csv")
    assert len(out) == 31 * len(noms)
    for r in out.itertuples():
        peak = noms[(noms.epic == r.epic) & (noms.sign == r.sign)].iloc[0]
        close([r.k2, r.start, r.days], [peak.loss, peak.start, peak.days])
        stamp = r.start + r.shift
        b = a[(a.epic == r.epic) & (a.bkjd >= stamp) & (a.bkjd < stamp + r.days)]
        assert len(b) == r.n and b.day.nunique() == r.nights
        if not len(b):
            assert not r.match and not r.strong
            continue
        z = r.sign * (1 - b.ratio) / b.err_f
        s = (z.groupby(b.day).median() >= 3).sum()
        close([r.ztf, r.z, r.supported], [r.sign * (1 - b.ratio.median()), z.median(), s])
        assert r.match == (r.z >= 3 and r.k2 * 0.5 <= r.ztf <= 2 * r.k2)
        assert r.strong == (r.match and s >= 2)


def pixel_audit():
    z = np.load(HERE / "event.npz")
    t = z["time"]
    assert z["sha256"].item() == "47b7d3c308fcf642b2be906acfe2effb2320e753a9bd08173702321ea307efbc"
    assert len(t) == 335 and np.all(np.diff(z["cad"]) > 0)
    assert t.min() >= 3357.25 and t.max() < 3365.25
    idx = np.floor((t - 3357.25) * 4).astype(int)
    assert (np.bincount(idx, minlength=32) >= 6).all()
    ap = (z["mask"] & 2) != 0
    y, x = np.indices(ap.shape)
    distance = np.min([np.maximum(abs(x - i), abs(y - j)) for j, i in zip(*np.where(ap))], axis=0)
    frame = z["frames"].astype(float)
    fluxes = {"SAP": z["sap"], "PDCSAP": z["pdc"]}
    for r in range(3):
        fluxes[f"pixels_{r}"] = frame[:, distance <= r].sum(axis=1)
    fluxes["ring"] = frame[:, (distance > 0) & (distance <= 2)].sum(axis=1)
    assert np.max(abs(fluxes["SAP"] - fluxes["pixels_0"])) < 0.004
    a = pd.read_csv(HERE / "apertures.csv").set_index("source")
    b = pd.read_csv(HERE / "profile.csv")
    close(b.start, 3357.25 + np.arange(32) * 0.25)
    for name, y in fluxes.items():
        medians = np.array([np.median(y[idx == i]) for i in range(32)])
        close(medians, b[name])
        lo, mid, hi = (np.median(v) for v in np.split(medians, [12, 20]))
        close(
            [lo, mid, hi, 1 - mid / min(lo, hi)], a.loc[name, ["left", "inside", "right", "loss"]]
        )
    m = pd.read_csv(HERE / "map.csv")
    close(m.mission.values, ap.ravel())
    close(m.expanded.values, (distance <= 2).ravel())
    for col, mask in zip(
        ("before", "inside", "after"), (idx < 12, (idx >= 12) & (idx < 20), idx >= 20)
    ):
        close(m[col], frame[mask].mean(axis=0).ravel())
    close(m.change, m.inside - 0.5 * (m.before + m.after))
    close(
        [m[m.mission].change.sum(), m[m.expanded & ~m.mission].change.sum()],
        [-4910.766803, 4870.226512],
        0.00001,
    )
    assert a.loc["pixels_0", "loss"] > 0.22 and abs(a.loc["pixels_2", "loss"]) < 0.001


def rejections(sustained, a):
    out = pd.read_csv(HERE / "rejected.csv")
    assert len(out) == 31 * len(sustained) == 186
    for (epic, start, days), depth in sustained.items():
        q = out[(out.epic == epic) & (out.start == start) & (out.days == days)]
        assert set(q["shift"]) == {0, *range(6, 21), *range(-20, -5)}
        for r in q.itertuples():
            close(depth, r.k2)
            lo = start + r.shift
            b = a[(a.epic == epic) & (a.bkjd >= lo) & (a.bkjd < lo + days)]
            assert len(b) == r.n and b.day.nunique() == r.nights
            assert not r.match and not r.strong
            if len(b):
                assert r.shift != 0
                z = (1 - b.ratio) / b.err_f
                close([r.ztf, r.z], [1 - b.ratio.median(), z.median()])
                assert (z.groupby(b.day).median() >= 3).sum() == r.supported
                assert r.ztf < depth * 0.5 or r.z < 3
    assert (out.n > 0).sum() == 47


if __name__ == "__main__":
    d, x = stars()
    a = exposures(d)
    events = check_search(d, x, a)
    outcomes(events, a)
    pixel_audit()
    print(
        f"OK. {len(d)} K2 stars, {len(a)} ground visits, {len(events)} primary predictions. Pixel sums, shifted controls and injections agree."
    )
