"""Offline cross-check of the retained reductions. Run from any directory."""

import io
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS

DIR = Path(__file__).resolve().parent
ARMS = ["space19", "ground17", "ground19"]
KINDS = ["primary", "secondary", "vetoed"]
QUAL = np.array(["clean", "masked", "other"])
SHIFT = np.r_[np.arange(-180, -4), 0, np.arange(5, 181)]
FIELDS = [
    "n",
    "coverage",
    "depth",
    "score",
    "inner",
    "outer",
    "add",
    "add_score",
    "add_inner",
    "add_outer",
]


def load(name):
    if name.endswith(".npz"):
        with np.load(DIR / name) as z:
            return pd.DataFrame({col: z[col] for col in z.files})
    return pd.read_csv(DIR / name)


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=1.0e-9, atol=2.0e-8, equal_nan=True)


def classes(q):
    return QUAL[np.select([q == 0, (q & (1664431 | 2048)) != 0], [0, 1], default=2)]


def palomar():
    tiles = load("tiles.csv")
    sched = load("scheduled.csv.gz")
    frames = load("frames.csv.gz")
    ids = ["campaign", "epic", "pid"]
    visits = load("visits.csv.gz")
    assert all(tiles.query("rank<=80").groupby("campaign").size() == 80)
    assert len(sched) == len(visits) == len(sched.merge(visits, on=ids, validate="1:1"))
    stars = load("stars.csv.gz")
    assert set(stars.epic) == set(sched.query("ranked").epic)
    assert all(stars.kp.between(12.8, 16) & (stars.cdpp <= 1200) & (stars.crowd >= 0.95))
    files = load("ztf_files.csv")
    assert len(files) == 320 and (files.bytes > 0).all() and (files.md5.str.len() == 32).all()
    points = load("detections.csv.gz")
    objects = load("objects.csv.gz")
    assert objects.oid.is_unique and objects.season.sum() == len(points)
    assert objects.distance.max() <= 1.5
    use = visits.query('state=="used"')
    d = (
        use.merge(frames, on=["pid", "campaign"], validate="m:1")
        .merge(objects[["oid", "clean", "median", "sigma"]], on="oid", validate="m:1")
        .merge(points, on=["epic", "campaign", "oid", "hmjd"], validate="1:1")
    )
    assert len(d) == len(use)
    assert all(
        (d.infobits < 33554432)
        & (d["flags"] == 0)
        & (d.err > 0)
        & (d.err <= 0.1)
        & (d.mag > 12.5)
        & (d.mag < 21)
        & (d.clean >= 30)
        & (d.dt.abs() <= 3)
    )
    # Independently call the Astropy travel-time routines for a distributed sample.
    s = d.iloc[np.linspace(0, len(d) - 1, 97, dtype=int)].merge(stars, on=["campaign", "epic"])
    loc = EarthLocation.from_geodetic(-116.863, 33.357, 1706)
    with iers.conf.set_temp("auto_download", False):
        mid = Time(
            s.obsjd.to_numpy() + s.exptime.to_numpy() / 172800,
            format="jd",
            scale="utc",
            location=loc,
        )
        pos = SkyCoord(s.ra.to_numpy(), s.dec.to_numpy(), unit="deg")
        t = (mid.tdb + mid.light_travel_time(pos)).jd
        h = (mid.utc + mid.light_travel_time(pos, kind="heliocentric")).mjd
    assert np.max(abs(t - 2454833 - s.bkjd)) < 0.002 / 86400
    assert np.max(abs((s.hmjd - h) * 86400 - s.dt)) < 0.002
    d["flux"] = np.exp(0.4 * np.log(10) * (d["median"] - d.mag))
    d["noise"] = np.maximum(0.01, np.maximum(d.sigma, d.err * d.flux * np.log(10) / 2.5))
    print("ZTF visits", len(visits), "accepted", len(d), "targets", d.epic.nunique())
    return {e: a[["bkjd", "flux", "noise"]].to_numpy() for e, a in d.groupby("epic")}


def sector2():
    overlap = load("overlap.csv")
    assert len(overlap) == 171 and overlap.stellar.sum() == 122
    selected = set(load("space19_stars.csv.gz").query("selected").epic)
    files = load("tess_files.csv.gz").dropna(subset=["sha256"]).sort_values("index")
    assert all((files.quality == 0) & (files.nframes == 900) & (files.release == 42))
    link = load("tess_support.csv").set_index("epic")
    out = {}
    with np.load(DIR / "tess.npz") as z:
        ep, idx, corr, f = (z[k] for k in ["epic", "index", "seconds", "flux"])
    assert np.array_equal(idx, files["index"]) and np.array_equal(ep, overlap.epic)
    assert set(ep) == set(link.index)
    mask = abs(idx[:, None] - idx)
    refs = [np.flatnonzero((gap >= 4) & (gap <= 24)) for gap in mask]
    times = files[["start", "end"]].to_numpy() + 2167
    for j, e in enumerate(ep):
        if e not in selected:
            continue
        flux = f[:, j].astype(float)
        base = np.full_like(flux, np.nan)
        for i, r in enumerate(refs):
            if len(r) >= 10 and (r < i).sum() >= 3 and (r > i).sum() >= 3:
                base[i] = np.median(flux[r], axis=0)
        norm = flux / np.where(base > 0, base, np.nan)
        sample = norm[np.isfinite(norm[:, 1]), 1]
        sigma = max(0.001, 1.4826 * np.median(abs(sample - np.median(sample))))
        close(link.loc[e, "sigma"], sigma)
        assert len(sample) == link.loc[e, "residuals"]
        keep = np.isfinite(norm).all(axis=1) & (len(sample) >= 120)
        out[e] = ((times + corr[:, j, None].astype(float) / 86400)[keep], norm[keep], sigma)
    print("TESS frames", len(files), "retained stars", len(out))
    return out


def predict(x, step, obs, space):
    """Dense design matrices. Rebuild independently at zero and complete attenuation."""
    n = len(x)
    out = np.full((n, len(FIELDS)), np.nan)
    out[:, 0] = 0
    if obs is None or not n:
        return out
    if space:
        time, flux, error = obs
        duration = time[:, 1] - time[:, 0]
        dt = np.minimum(x[:, None] + step / 2, time[:, 1]) - np.maximum(
            x[:, None] - step / 2, time[:, 0]
        )
        dt[dt < 0] = 0
        ok = dt.sum(axis=1) >= 0.8 * step
        a = dt[ok] / duration
        denom = np.sqrt((a * a).sum(axis=1))
        out[ok, 0] = np.sum(a > 0, axis=1)
        out[ok, 1] = np.clip(dt[ok].sum(axis=1) / step, 0, 1)
        for frac in [0, 1]:
            y = 1 - flux * (1 - frac * a[:, :, None])
            val = (y * a[:, :, None]).sum(axis=1) / denom[:, None] ** 2
            start = 2 + 4 * frac
            out[ok, start : start + 4] = np.column_stack(
                (val[:, 1], val[:, 1] * denom / error, val[:, 0], val[:, 2])
            )
    else:
        t, flux, error = obs.T
        mask = (t >= x[:, None] - step / 2) & (t < x[:, None] + step / 2)
        ok = mask.any(axis=1)
        w = mask[ok]
        count = w.sum(axis=1)
        out[ok, 0] = count
        if not len(count):
            return out
        for frac in [0, 1]:
            y = 1 - flux * (1 - frac)
            start = 2 + 4 * frac
            low = np.min(np.where(w, y, np.inf), axis=1)
            out[ok, start : start + 4] = np.column_stack(
                (w @ y / count, w @ (y / error) / count, low, low)
            )
    out[:, 6:] -= out[:, 2:6]
    return out


def threshold(a, k, f, space):
    v = a[:, 2:6] + f * a[:, 6:]
    positive = (v[:, 2] > 0) & (v[:, 3] > 0)
    good = (v[:, 1] >= 5) & (v[:, 0] >= 0.5 * k) & (v[:, 0] <= 2 * k)
    if space:
        return good & positive, good & positive
    return good, good & positive & (a[:, 0] >= 2)


def episode():
    """Recalculate all 22 SAP series and independently integrate the two TESS images."""
    c = load("coarse.csv.gz")
    sources = load("overlap.csv").set_index("epic")
    manifest = load("tess_files.csv.gz").set_index("index")
    quiet = load("space19_stars.csv.gz").query("selected").set_index("epic")
    peaks = load("space19_hits.npz")
    frame_ids = [7271, 7272]
    with np.load(DIR / "tess.npz") as t:
        ids = pd.Index(t["epic"]).get_indexer(quiet.index)
        j = pd.Index(t["index"]).get_indexer(frame_ids)
        fx = t["flux"][j][:, ids]
        corr = t["seconds"][j][:, ids]
    with np.load(DIR / "episode.npz") as data:
        raw = {name: data[name] for name in data.files}
    assert np.array_equal(quiet.index, raw["epic"])
    for j, e in enumerate(raw["epic"]):
        cad = raw["cad"][j]
        t, sap, q = (raw[name][j].astype(float) for name in ["time", "sap", "quality"])
        ref = (q == 0) & np.isfinite(t) & np.isfinite(sap)
        continuum = np.full(len(cad), np.nan)
        anchors = np.where(ref)[0]
        for i, k in enumerate(cad):
            offset = cad[anchors] - k
            near = anchors[(abs(offset) >= 4) & (abs(offset) <= 24)]
            if len(near) >= 10 and (near < i).sum() >= 3 and (near > i).sum() >= 3:
                continuum[i] = np.median(sap[near])
        y = 1 - sap / np.where(continuum > 0, continuum, np.nan)
        y[~np.isfinite(t)] = np.nan
        residual = y[ref & np.isfinite(y)]
        sigma = max(0.001, 1.4826 * np.median(abs(residual - np.median(residual))))
        close(quiet.loc[e, "sigma"], sigma)
        assert np.isfinite(y).sum() == quiet.loc[e, "valid"]
        assert np.array_equal(cad[y >= max(0.03, 7 * sigma)], peaks.loc[peaks.epic == e, "cad"])
        rec = c[c.epic == e]
        where = np.flatnonzero(abs(cad - 168205) <= 18)
        close(rec.loss, y[where])
        close(rec.time, t[where])
        close(rec.q, q[where])
        center = np.flatnonzero(cad == 168205).item()
        distance = abs(cad - 168205)
        for key in ["x", "y"]:
            a = raw[key][j].astype(float)
            neighbors = (
                (distance >= 4) & (distance <= 24) & (q == 0) & np.isfinite(a) & np.isfinite(t)
            )
            observed = rec.loc[rec.cad == 168205, "delta_" + key].item()
            close(observed, a[center] - np.median(a[neighbors]))
    coords = sources.loc[quiet.index, ["tess_ra", "tess_dec"]].to_numpy()
    location = EarthLocation.from_geocentric(0, 0, 0, unit="m")
    for j, idx in enumerate(frame_ids):
        h = raw[f"header{idx}"].tobytes()
        img = raw[f"strip{idx}"]
        assert sha256(h + img.astype(">f4").tobytes()).hexdigest() == manifest.loc[idx, "sha256"]
        f = io.BytesIO(h)
        p = fits.Header.fromfile(f)
        hd = fits.Header.fromfile(f)
        assert p["DATA_REL"] == 42 and p["FFIINDEX"] == idx and hd["DQUALITY"] == 0
        a, b = hd["TSTART"] - hd["BARYCORR"], hd["TSTOP"] - hd["BARYCORR"]
        close([a, b], manifest.loc[idx, ["start", "end"]].to_numpy(float))
        mid = Time(2457000 + (a + b) / 2, scale="tdb", format="jd", location=location)
        with iers.conf.set_temp("auto_download", False):
            delay = mid.light_travel_time(SkyCoord(coords, unit="deg")).to_value("s")
        assert np.max(abs(delay - corr[j])) < 0.001
        # Integrate each source independently by vertical slices.
        locations = WCS(hd, fix=False).all_world2pix(coords, 0)
        pixel = np.arange(-3, 4)
        offsets = (np.arange(1024) + 0.5) / 1024 - 0.5
        yy, xx = np.indices(img.shape)
        for m, (x, y) in enumerate(locations):
            x -= 1640
            i, k = round(x), round(y)
            dist = (xx - x) ** 2 + (yy - y) ** 2
            sky = np.nanmedian(img[(dist >= 16) & (dist <= 36)].astype(float))
            values = img[k - 3 : k + 4, i - 3 : i + 4].astype(float) - sky
            dx = (i - x + pixel)[:, None] + offsets
            dy = (k - y + pixel)[:, None, None]
            for r, radius in enumerate([1.2, 1.8, 2.4]):
                edge = np.sqrt(np.clip(radius**2 - dx**2, 0, None))
                height = np.maximum(0, np.minimum(edge, dy + 0.5) - np.maximum(-edge, dy - 0.5))
                total = np.sum(values * height.mean(axis=2))
                assert np.isclose(total, fx[j, m, r], rtol=0.00005)
    print("K2 reference series", len(quiet), "TESS aperture checks", len(quiet) * 6)


def adjacent():
    """Rebuild the post hoc diagnostic without needing a TESS local fit."""
    frame = load("tess_files.csv.gz").dropna(subset=["sha256"]).set_index("index")
    cut = load("coarse.csv.gz").query("cad==168205")
    events = cut[cut.loss >= np.maximum(7 * cut.sigma, 0.03)].set_index("epic")
    step = load("space19_stars.csv.gz").set_index("epic").loc[events.index, "step"].to_numpy()
    with np.load(DIR / "tess.npz") as z:
        j = pd.Index(z["epic"]).get_indexer(events.index)
        fi = z["index"]
        values = z["flux"][:, j, :].astype(float)
        where = np.flatnonzero((fi == 7271) | (fi == 7272))
        corr = z["seconds"][where][:, j].astype(float) / 86400
    assert fi[where].tolist() == [7271, 7272] and len(events) == 21
    t = frame.loc[[7271, 7272], ["start", "end"]].to_numpy() + 2167
    delta = t.mean(axis=1)[:, None] + corr - events.time.to_numpy()
    length = t[:, 1, None] - t[:, 0, None]
    # The box is strictly contained in the union of two TESS integrations.
    assert np.all(delta[0] < 0) and np.all(delta[1] > 0)
    offsets = np.array([-2, 0, 2])[:, None, None] / 86400
    w = (0.5 * (length + step) - abs(delta - offsets)) / length
    assert np.all((w > 0) & (w < 1))
    first, second = values[where]
    assert (first > 0).all() and (second > 0).all()
    ids = np.where((fi[:-1] >= 6775) & (fi[1:] <= 6947) & (np.diff(fi) == 1))[0]
    ratio = values[ids] / values[ids + 1]
    ref = np.where((values[ids] > 0) & (values[ids + 1] > 0), (ratio - 1) / (ratio + 1), np.nan)
    mu = np.nanmedian(ref, axis=0)
    noise = np.maximum(0.001, 1.4826 * np.nanmedian(abs(ref - mu), axis=0))
    y = (first - second) / (first + second) - mu
    actual = load("contrast.csv").set_index(["epic", "aperture"])
    assert len(actual) == 63 and actual["count"].min() >= 100
    for q, r in enumerate([1.2, 1.8, 2.4]):
        d = actual.xs(r, level="aperture").loc[events.index]
        close(d["count"], np.sum(np.isfinite(ref[:, :, q]), axis=0))
        close(d.w1, w[1, 0])
        close(d.w2, w[1, 1])
        close(d["first"], first[:, q])
        close(d.second, second[:, q])
        close(d.reference, mu[:, q])
        close(d.sigma, noise[:, q])
        close(d.measured, y[:, q])
        for scale, col, dev in [(1, "expected", "residual"), (0.5, "half", "half_residual")]:
            k = events.loss.to_numpy() * scale
            expected = k * (w[:, 1] - w[:, 0]) / (2 - k * w.sum(axis=1))
            close(d[col], expected[1])
            close(d[dev], (expected.min(axis=0) - y[:, q]) / noise[:, q])
    ctrl = load("reference_contrasts.csv")
    close(ctrl["first"], fi[ids])
    close(ctrl.measured, np.nanmedian(ref[:, :, 1] - mu[:, 1], axis=1))
    counts = (actual.groupby("epic")[["residual", "half_residual"]].min() >= 5).sum()
    assert counts.tolist() == [21, 20]
    print(
        "Adjacent frames", len(ids), "reference pairs, disagreed in all apertures", counts.tolist()
    )


def recheck(label, foreign):
    sky = label == "space19"
    k2 = load("k2_files.csv.gz")
    group = load(label + "_stars.csv.gz")
    ids = load("overlap.csv") if sky else load("stars.csv.gz").query("campaign==" + label[-2:])
    assert set(group.epic) == set(ids.epic) & set(k2[k2.sha256.notna()].epic)
    assert all(
        group.selected
        == (
            group.eligible
            & (group.references >= 120)
            & (group.sigma <= 0.015)
            & (group.spread <= 0.05)
        )
    )
    stars = group[group.selected].set_index("epic")
    cad = load(label + "_cadences.csv").set_index("cad")
    hits = load(label + "_hits.npz")
    pairs = load(label + "_pairs.npz")
    assert stars.valid.sum() == cad.n.sum() and len(hits) == cad.hits.sum()
    for data in [hits, pairs]:
        if len(data):
            close(data.loss, 1 - data.sap / data.base)
            assert not data.duplicated(["epic", "cad"]).any()
    assert np.array_equal(hits.groupby("cad").size().reindex(cad.index, fill_value=0), cad.hits)
    assert all(hits.loss >= np.maximum(0.03, 7 * stars.loc[hits.epic, "sigma"].to_numpy()))
    if sky:
        event = load("coarse.csv.gz")
        peak = event.query("cad==168205")
        assert len(peak) == 22 and all((peak.q & 4) > 0)
        assert peak.pdcsap.eq(0).all()
        assert event.query("168194<=cad<=168204").sap.isna().all()
        assert np.isclose(peak.loss.median(), 0.555154, atol=0.000001)
        assert np.isclose(np.hypot(peak.delta_x, peak.delta_y).median(), 3.36050, atol=0.00001)
        assert (peak.loss >= np.maximum(7 * peak.sigma, 0.03)).sum() == 21
        for e, w in event.groupby("epic"):
            m = np.isfinite(w.time)
            independent = predict(w.time.to_numpy()[m], stars.loc[e, "step"], foreign[e], True)
            assert np.array_equal(independent[:, 0] > 0, w.depth.notna().to_numpy()[m])
            close(independent[:, 2:4], w.loc[m, ["depth", "score"]].to_numpy())
    offsets = np.zeros((3, 3, len(SHIFT), 3), int)
    records = load("events.csv")
    records = records[records.arm == label]
    traces = {e: d for e, d in hits.groupby("epic")}
    obs = {e: d for e, d in pairs.groupby("epic")}
    flags = {e: d for e, d in records.groupby("epic")}
    results = np.zeros((2, 4, 3, 6), int)
    number_events = 0
    for e, r in stars.iterrows():
        h = traces.get(e, hits.iloc[:0])
        assert r.triggers == len(h)
        all_count = cad.loc[h.cad]
        veto = ((all_count.n > 20) & ((all_count.hits - 1) * 20 >= all_count.n - 1)).to_numpy()
        traces_to_check = [h, h[~veto]]
        centers = {}
        for method, d in enumerate(traces_to_check):
            if not len(d):
                continue
            row = d.loc[d.loss.idxmax()]
            if max(abs(d.cad - row.cad)) > 4:
                continue
            kind = 2 if method == 0 and veto[h.index.get_loc(row.name)] else method
            centers.setdefault(row.cad, []).append(kind)
        listed = flags.get(e, records.iloc[:0])
        assert set(centers) == set(listed.cad)
        for event in listed.itertuples():
            number_events += 1
            q = list(QUAL).index(event.quality)
            a = predict(event.time + r.step * SHIFT, r.step, foreign.get(e), sky)
            observed = a[:, 0] > 0
            ok, strong = threshold(a, event.loss, 0, sky)
            assert bool(observed[SHIFT == 0][0]) == event.sampled
            assert (
                bool(ok[SHIFT == 0][0]) == event.passed
                and bool(strong[SHIFT == 0][0]) == event.strong
            )
            assert int(observed[SHIFT != 0].sum()) == event.shifted
            assert int(ok[SHIFT != 0].sum()) == event.shift_pass
            close(event.loss, h[h.cad == event.cad].loss.item())
            if event.sampled:
                close(a[SHIFT == 0, :6][0], [getattr(event, col) for col in FIELDS[:6]])
            methods = [j for j, k in enumerate(KINDS) if getattr(event, k)]
            assert methods == centers[event.cad]
            for j in methods:
                offsets[j, q] += np.column_stack([observed, ok, strong]).astype(int)
        d = obs.get(e)
        if d is None:
            continue
        a = predict(d.time.to_numpy(), r.step, foreign.get(e), sky)
        assert np.all(a[:, 0] > 0)
        close(a, d[FIELDS].to_numpy())
        k = d.loss.to_numpy()
        trigger = k >= max(0.03, 7 * r.sigma)
        c = d.cad.to_numpy()
        assert np.array_equal(trigger, np.isin(c, h.cad))
        counts = cad.loc[c]
        clean = (counts.n.to_numpy() <= 20) | (
            (counts.hits.to_numpy() - trigger) * 20 < counts.n.to_numpy() - 1
        )
        ids = classes(d.q)
        for method, t in enumerate(traces_to_check):
            alone = np.all(abs(c[:, None] - t.cad.to_numpy()) <= 4, axis=1)
            limit = t.loss.max() if len(t) else -np.inf
            for m, f in enumerate([0, 0.03, 0.10, 0.30]):
                x = 1 - (1 - k) * (1 - f)
                hit = x >= max(0.03, 7 * r.sigma)
                keep = clean & alone & hit & (x >= limit - 1e-14)
                passed, strong = threshold(a, x, f, sky)
                matrix = np.column_stack(
                    [np.ones(len(hit)), hit, keep, hit & passed, keep & passed, keep & strong]
                )
                for i, name in enumerate(QUAL):
                    results[method, m, i] += matrix[ids == name].sum(axis=0).astype(int)
    assert len(records) == number_events
    shifts = load("offsets.csv.gz")
    rows = shifts[shifts.arm == label]
    assert np.array_equal(rows["shift"].to_numpy(), np.tile(SHIFT, 9))
    assert np.array_equal(rows[["sampled", "passed", "strong"]].to_numpy(), offsets.reshape(-1, 3))
    trials = load("injections.csv")
    wanted = ["sampled", "trigger", "selected", "independent", "recovered", "strong"]
    if len(pairs):
        sim = trials[trials.arm == label]
        assert np.array_equal(sim[wanted].to_numpy(), results.reshape(-1, 6))
    print(
        label,
        "quiet",
        len(stars),
        "paired windows",
        len(pairs),
        "primary",
        int(records.primary.sum()),
        "secondary",
        int(records.secondary.sum()),
        "matched",
        int(records.passed.sum()),
    )


if __name__ == "__main__":
    k2 = load("k2_files.csv.gz")
    assert k2.epic.is_unique and len(k2) == 5867
    assert all(k2.sha256.dropna().str.len() == 64)
    assert all(k2.error.isna() == (k2.rows > 0))
    recheck(ARMS[0], sector2())
    episode()
    adjacent()
    data = palomar()
    for arm in ARMS[1:]:
        recheck(arm, data)
    print("OK")
