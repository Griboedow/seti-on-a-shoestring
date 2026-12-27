"""Measure NEOWISE before examining any matched optical flux."""

import gzip
import sys

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

from common import ROOT, log, read, schedule, sha, write
from fetch import cache

AU_DAY = (u.au / c).to_value(u.day)
LN10 = 0.4 * np.log(10.0)
FROZEN = [
    "plan.md",
    "infrared.py",
    "schedules.csv",
    "gaia.csv.gz",
    "gaia_queries.csv",
    "stars.csv.gz",
    "times.csv",
    "assignments.csv.gz",
    "infrared.csv.gz",
    "inventory.csv",
    "summary.csv",
    "counts.csv",
    "candidates.csv",
    "forecast.csv",
    "ir_power.csv",
]
SCREENS = [
    ("deep", 1.0, 0.12, 4.0, 0.08, 2.5),
    ("bright", -1.0, 0.12, 4.0, 0.08, 2.5),
    ("weak", 1.0, 0.08, 3.0, 0.05, 2.0),
]
CAPS = {"suspect": 120, "clean": 60, "bright": 60, "weak": 60}
FORECAST = [
    "tic",
    "rank",
    "source_id",
    "sector",
    "scan_id",
    "frame_num",
    "mjd",
    "btjd",
    "ra",
    "dec",
    "separation",
    "tmag",
    "w1",
    "w2",
    "loss1",
    "loss2",
    "sig1",
    "sig2",
    "class",
    "cc_flags",
    "moon_masked",
    "qual_frame",
    "nb",
    "w1rchi2",
    "w2rchi2",
    "near",
    "before",
    "after",
]


def sector_clock(selected):
    a = read("assignments.csv.gz")
    times = schedule()
    return {
        i: np.array([[s, start, end] for s in g.sector for start, end in times[s]])
        for i, g in a[a.tic.isin(selected)].groupby("tic")
    }


def detect_sectors(t, windows):
    sector, start, end = windows.T
    j = np.searchsorted(start, t, side="right") - 1
    return np.where((j >= 0) & (t <= end[j]), sector[j], 0).astype(int)


def cone(d, s, windows):
    # Position and time depend on the Gaia astrometry, never on a fitted dip time.
    correction = np.where(d.mjd.values < 57196.47882488, 1.57, 0.57)
    t = Time(d.mjd.values - correction / 86400.0, format="mjd", scale="utc")
    x, y, z = get_body_barycentric("earth", t).xyz.to_value(u.au)
    a, b = np.radians([s.ra, s.dec])
    proj = np.cos(a) * x + np.sin(a) * y
    east = np.cos(a) * y - np.sin(a) * x
    north = z * np.cos(b) - proj * np.sin(b)
    year = (t.mjd - 51544.5) / 365.25 - 16
    dx = 3600 * (d.ra - s.ra) * np.cos(b) + (s.parallax * east - year * s.pmra) * 0.001
    dy = 3600 * (d.dec - s.dec) + (s.parallax * north - year * s.pmdec) * 0.001
    d = d.copy()
    d["separation"] = np.hypot(dx, dy)
    d["sector"] = detect_sectors(t.mjd, windows)
    d["btjd"] = t.tdb.jd - 2457000 + AU_DAY * (proj * np.cos(b) + z * np.sin(b))
    d["inside"] = d.separation <= 1.5
    n = d.groupby(["scan_id", "frame_num"]).inside.transform("sum")
    d["overlap"] = d.sector > 0
    sat = (d.w1sat != 0) | (d.w2sat != 0)
    gated = d.sso_flg != 0
    phot = (
        d.w1sigmpro.between(0, 0.1, inclusive="right")
        & d.w2sigmpro.between(0, 0.1, inclusive="right")
        & d.w1mpro.notna()
        & d.w2mpro.notna()
    )
    sus = (
        d.cc_flags.ne("0000")
        | d.moon_masked.ne("00")
        | (d.qual_frame == 0)
        | (d.nb != 1)
        | (d.w1rchi2 > 10)
        | (d.w2rchi2 > 10)
    ).fillna(True)
    d["reason"] = np.select(
        [n == 0, n > 1, ~d.inside, sat, gated, ~phot, sus],
        ["no_match", "ambiguous", "extra", "saturated", "solar", "quality", "suspect"],
        "clean",
    )
    # For the frame ledger count exactly one row per distinct exposure, including no matches.
    ledger = d.sort_values("separation").drop_duplicates(["scan_id", "frame_num"])
    x = d[d.reason.isin(["clean", "suspect"])].sort_values("mjd").copy()
    return x, ledger


def curve(x):
    x["a"] = 10 ** (-0.4 * x.w1mpro)
    x["b"] = 10 ** (-0.4 * x.w2mpro)
    clean = x[x.reason == "clean"]
    scans = clean.groupby("scan_id")[["a", "b", "mjd"]].median()
    med = scans[["a", "b"]].median().to_numpy()
    f = scans[["a", "b"]].values / med
    scatter = np.median(abs(f - 1), axis=0) * 1.4826
    level = x[["a", "b"]].values / med
    formal = level * LN10 * x[["w1sigmpro", "w2sigmpro"]].values
    sigma = np.maximum(formal, np.maximum(0.018, scatter))
    stable = scans[(abs(f - 1) <= 0.08).all(axis=1)]
    return len(scans), med, scatter, level, sigma, stable


def flags(loss, sigma, rule):
    _, sign, a, sa, b, sb = rule
    value = loss * sign
    return (
        (value[:, 0] >= a)
        & (value[:, 1] >= b)
        & (value[:, 0] >= sigma[:, 0] * sa)
        & (value[:, 1] >= sigma[:, 1] * sb)
        & (abs(loss[:, 0] - loss[:, 1]) <= 0.12)
    )


def anchors(x, stable):
    # The nearest distinct anchor on each side must be in a different scan.
    if stable.empty:
        return np.full((2, len(x)), np.inf)
    ref = stable.sort_values("mjd")
    t = x.mjd.values
    z = ref.mjd.values
    names = ref.index.values
    before = np.searchsorted(z, t, side="left") - 1
    after = np.searchsorted(z, t, side="right")
    before -= names[before.clip(0, len(z) - 1)] == x.scan_id.values
    after += names[after.clip(0, len(z) - 1)] == x.scan_id.values
    return np.vstack(
        (
            np.where(before < 0, np.inf, t - z[before.clip(0, len(z) - 1)]),
            np.where(after >= len(z), np.inf, z[after.clip(0, len(z) - 1)] - t),
        )
    )


def sensitivity(s, x, level, sigma, timing):
    # One scan at a time, retaining all other possible triggers in the real record.
    codes, ids = pd.factorize(x.scan_id)

    def anyhit(mask):
        return np.bincount(codes, weights=mask, minlength=len(ids)) > 0

    baseline = anyhit(flags(1 - level, sigma, SCREENS[0]))
    clean = anyhit(x.reason == "clean")
    scheduled = anyhit(x.overlap)
    alone = (baseline.sum() - baseline.astype(int)) == 0
    anchored = (timing <= 1.0).all(axis=0)
    rows = []
    for depth in [0.0, 0.15, 0.30, -0.30]:
        loss = 1 - level * (1 - depth)
        good = flags(loss, sigma, SCREENS[0])
        pass_now = good & x.overlap.values
        has = anyhit(pass_now)
        no_conflict = ~anyhit(loss[:, 0] < 0.05)
        # Select the deepest triggered frame first, exactly as for real forecasts.
        qualified = np.flatnonzero(good)
        order = qualified[np.argsort(-loss[qualified, 0], kind="stable")]
        _, first = np.unique(codes[order], return_index=True)
        deepest = np.zeros(len(x), bool)
        deepest[order[first]] = True
        conservative = anyhit(pass_now & anchored & deepest) & no_conflict & alone
        for cat, m in [("clean", clean), ("suspect", ~clean)]:
            subset = m & scheduled
            rows.append(
                {
                    "tic": s.tic,
                    "category": cat,
                    "injected": depth,
                    "trials": subset.sum(),
                    "detected": (has & subset).sum(),
                    "isolated": (conservative & subset).sum(),
                }
            )
    return rows


def process(s, d, windows):
    x, ledger = cone(d, s, windows)
    coverage = {
        "tic": s.tic,
        "rank": s.rank,
        "rows": len(d),
        "sectors": s.sectors,
        "frames": len(ledger),
        "nscan": x.scan_id.nunique(),
        "scheduled_frames": ledger.overlap.sum(),
        "sectors_observed": ledger.loc[ledger.overlap, "sector"].nunique(),
        "scheduled_scans": x.loc[x.overlap, "scan_id"].nunique(),
        "quiet": False,
    }
    for cat in ["no_match", "ambiguous", "saturated", "solar", "quality", "clean", "suspect"]:
        coverage[cat] = (ledger.reason == cat).sum()
        coverage[cat + "_scheduled"] = ((ledger.reason == cat) & ledger.overlap).sum()
    assert sum(
        coverage[cat]
        for cat in ["no_match", "ambiguous", "saturated", "solar", "quality", "clean", "suspect"]
    ) == len(ledger)
    count = x.loc[x.reason == "clean", "scan_id"].nunique()
    coverage["reference_scans"] = count
    if count < 50:
        return coverage, [], [], []
    n, ref, scatter, level, sigma, stable = curve(x)
    assert n == count
    coverage.update(
        w1=-2.5 * np.log10(ref[0]),
        w2=-2.5 * np.log10(ref[1]),
        scatter1=scatter[0],
        scatter2=scatter[1],
    )
    if scatter[0] > 0.04 or scatter[1] > 0.06:
        return coverage, [], [], []
    coverage["quiet"] = True
    loss = 1 - level
    times = anchors(x, stable)
    tests, kept = [], []
    for rule in SCREENS:
        label, sign = rule[:2]
        hit = flags(loss, sigma, rule)
        if label == "deep":
            groups = {
                "clean": x.reason.eq("clean").values,
                "frame_zero": x.qual_frame.eq(0).values,
                "other_suspect": (x.reason.eq("suspect") & x.qual_frame.ne(0)).values,
            }
            for key, mask in groups.items():
                scheduled = mask & x.overlap.values
                coverage[key + "_frames"] = int(mask.sum())
                coverage[key + "_triggers"] = int((mask & hit).sum())
                coverage[key + "_in_schedule"] = int(scheduled.sum())
                coverage[key + "_triggers_in_schedule"] = int((scheduled & hit).sum())
        i = np.flatnonzero(hit)
        ids = x.scan_id.values
        m = len(np.unique(ids[i]))
        info = {
            "tic": s.tic,
            "screen": label,
            "trigger_frames": len(i),
            "trigger_scans": m,
            "scheduled_trigger_scans": len(np.unique(ids[i][x.overlap.values[i]])),
            "only_scan": m == 1,
            "no_conflict": False,
            "bracketed": False,
            "scheduled": False,
            "suspect": False,
        }
        tests.append(info)
        if m != 1:
            continue
        if (loss[ids == ids[i[0]], 0] * sign < 0.05).any():
            continue
        info["no_conflict"] = True
        j = i[np.argmax(loss[i, 0] * sign)]
        flagged = bool((x.reason.values[i] == "suspect").all())
        info["suspect"] = flagged
        info["bracketed"] = bool((times[:, j] <= 1.0).all())
        info["scheduled"] = bool(x.overlap.iloc[j])
        if not (info["scheduled"] and info["bracketed"]):
            continue
        if label != "deep" and not flagged:
            continue
        r = x.iloc[j]
        event = {
            col: r[col]
            for col in [
                "mjd",
                "btjd",
                "ra",
                "dec",
                "sector",
                "scan_id",
                "frame_num",
                "cc_flags",
                "moon_masked",
                "qual_frame",
                "nb",
                "w1rchi2",
                "w2rchi2",
                "separation",
            ]
        }
        event.update(
            tic=s.tic,
            rank=s.rank,
            source_id=s.source_id,
            tmag=s.tmag,
            near=s.near,
            w1=coverage["w1"],
            w2=coverage["w2"],
            loss1=loss[j, 0],
            loss2=loss[j, 1],
            sig1=loss[j, 0] / sigma[j, 0],
            sig2=loss[j, 1] / sigma[j, 1],
            before=times[0, j],
            after=times[1, j],
        )
        event["class"] = ("suspect" if flagged else "clean") if label == "deep" else label
        kept.append(event)
    power = sensitivity(s, x, level, sigma, times)
    return coverage, tests, kept, power


def choose(candidates):
    q = candidates.copy()
    q["priority"] = q["class"].map({key: i for i, key in enumerate(CAPS)})
    q = q.sort_values(
        ["priority", "sig1", "tic"], key=lambda x: -x.abs() if x.name == "sig1" else x
    )
    q = q.drop_duplicates("tic")
    out = [q[q["class"] == key][:n] for key, n in CAPS.items()]
    return pd.concat(out).drop(columns="priority").reset_index(drop=True)


def ingest():
    # Preserve only the published cone columns, in TIC and chronological order.
    stars = read("stars.csv.gz")
    raw = []
    items = []
    for s in stars.itertuples():
        path = cache(s)
        if not path.exists():
            continue
        t = read(path)
        t["tic"] = s.tic
        items.append(
            {
                "rank": s.rank,
                "tic": s.tic,
                "rows": len(t),
                "sha256": sha(gzip.decompress(path.read_bytes())),
            }
        )
        raw.append(t)
    data = pd.concat(raw, ignore_index=True)
    data = data.sort_values(["tic", "mjd", "scan_id", "frame_num", "ra", "dec"])
    write(data, "infrared.csv.gz")
    write(pd.DataFrame(items), "inventory.csv")


def measure(d, stars, save=False):
    mapping = {s.tic: s for s in stars.itertuples()}
    clocks = sector_clock(d.tic.unique())
    outcomes = []
    for i, g in d.groupby("tic"):
        outcomes.append(process(mapping[i], g, clocks[i]))
    summary = pd.DataFrame([s for s, c, h, y in outcomes])
    counts = pd.DataFrame([k for s, c, h, y in outcomes for k in c])
    all_hits = pd.DataFrame([k for s, c, h, y in outcomes for k in h], columns=FORECAST)
    power = pd.DataFrame([k for s, c, h, y in outcomes for k in y])
    forecast = choose(all_hits)
    log(
        "targets",
        len(outcomes),
        "frames",
        summary.frames.sum(),
        "in schedule",
        summary.scheduled_frames.sum(),
        "quiet",
        summary.quiet.sum(),
        "forecasts",
        len(forecast),
    )
    if len(counts):
        print(
            counts.groupby("screen")[
                [
                    "trigger_scans",
                    "scheduled_trigger_scans",
                    "only_scan",
                    "no_conflict",
                    "bracketed",
                    "scheduled",
                ]
            ].sum()
        )
        print(forecast["class"].value_counts())
    if save:
        for t, name in [
            (summary, "summary.csv"),
            (counts, "counts.csv"),
            (all_hits, "candidates.csv"),
            (power, "ir_power.csv"),
            (forecast, "forecast.csv"),
        ]:
            write(t, name)
    return outcomes


def freeze():
    record = "".join(sha((ROOT / n).read_bytes()) + "  " + n + "\n" for n in FROZEN)
    digest = ROOT / "predictions.sha256"
    if digest.exists():
        assert digest.read_text() == record
    else:
        digest.write_bytes(record.encode())
    log("forecast digest", sha(record.encode()))


def run():
    x = read("stars.csv.gz").set_index("tic", drop=False)
    if "--progress" in sys.argv:
        chosen = x[[cache(s).exists() for s in x.itertuples()]]
        data = pd.concat(
            [read(cache(s)).assign(tic=s.tic) for s in chosen.itertuples()], ignore_index=True
        )
        measure(data, chosen)
    else:
        if "--ingest" in sys.argv:
            ingest()
        measure(read("infrared.csv.gz"), x, save=True)
        freeze()


if __name__ == "__main__":
    run()
