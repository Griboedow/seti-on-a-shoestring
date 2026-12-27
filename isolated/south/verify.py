"""Audit sample separation, fixed box support, reference images and phase counts."""

import hashlib
import sys
import zipfile

import numpy as np
import pandas as pd
from phot import ROOT, clean, file


def get(split, rows, archives):
    archive = pd.read_csv(ROOT / f"{split}_files.csv").set_index("sector")
    data = pd.read_csv(ROOT / f"{split}.csv.gz")
    assert set(archive.index) == set(data.sector) == set(rows.sector)
    assert not data.duplicated(["sector", "index"]).any()
    for r in rows.itertuples():
        entry = archive.loc[r.sector]
        d = data[data.sector == r.sector]
        assert len(d) == entry.usable and (d.seconds == r.seconds).all()
        assert d.bjd.is_monotonic_increasing and d["index"].between(0, entry.records - 1).all()
        if archives:
            with zipfile.ZipFile(file(r)) as z:
                assert hashlib.sha256(z.read(entry["product"])).hexdigest() == entry.sha256
    result = clean(data)
    print(split, len(rows), "files", len(data), "exposures", len(result), "with local reference")
    return result


def windows(g, r, n):
    t = g.bjd.to_numpy()
    signal = np.clip(g[["large_z", "small_z"]].to_numpy() * r.sign, -15, 15)
    duration = r.width / 2
    cad = g.seconds.to_numpy()
    shifts = np.arange(n) * r.period / n
    cycles = np.arange(
        np.floor((min(t) - r.epoch) / r.period) - 1, np.ceil((max(t) - r.epoch) / r.period) + 1
    )
    records = []
    for offset in shifts:
        a = []
        for center in r.epoch + offset + cycles * r.period:
            lo, hi = np.searchsorted(t, [center - duration, center + duration])
            if hi > lo and cad[lo] * (hi - lo) >= r.width * 43200 - 0.01:
                a.append((hi - lo, signal[lo:hi].sum(0)))
        count = sum(m for m, _ in a)
        hits = sum(min(y) >= 3 * np.sqrt(m) for m, y in a)
        score = min(np.sum([y for _, y in a], axis=0)) / np.sqrt(count) if a else np.nan
        records.append((len(a), hits, count, score))
    covered, hits, samples, score = records[0]
    assert (covered, hits, samples) == (r.covered, r.supported, r.points)
    np.testing.assert_allclose(score, r.stat, rtol=1.0e-9)
    if n == 1:
        return
    control = [s for k, _, _, s in records if k >= 2]
    upper = np.mean(np.array(control) >= score - 1.0e-8)
    assert r.tested == len(control) and np.isclose(upper, r.upper)
    assert r.timing_pass == (hits >= 2 and score >= 5 and len(control) >= 500 and upper < 0.01)
    print(round(r.period, 5), "days", hits, "of", covered, "upper fraction", round(upper, 6))


def position(g, r):
    meta = pd.read_csv(ROOT / "test_files.csv").set_index("sector")
    events = pd.read_csv(ROOT / "events.csv")
    info = pd.read_csv(ROOT / "localization.csv").set_index("sector")
    with np.load(ROOT / "pixels.npz", allow_pickle=False) as cubes:
        for a in events[np.isclose(events.period, r.period)].itertuples():
            m = meta.loc[a.sector]
            b = info.loc[a.sector]
            d = g[g.sector == a.sector]
            dt = abs(d.bjd - a.bjd).to_numpy() / r.width
            choose = (dt <= 0.5) | ((dt >= 1.5) & (dt <= 3))
            primary = dt[choose] <= 0.5
            v, u = np.indices((13, 13))
            radius = np.hypot(u - m.x, v - m.y)
            flux = cubes[f"sector{a.sector}"].astype(float)
            assert len(flux) == choose.sum()
            assert a.n == primary.sum() == b.samples
            np.testing.assert_allclose(
                flux[:, radius <= 2].sum(1), d.large[choose], atol=2e-5, rtol=2e-6
            )
            difference = flux[~primary].mean(0) - flux[primary].mean(0)
            field = (radius <= 2.4) & (difference > 0)
            x, y = [np.average(coord[field], weights=difference[field]) for coord in (u, v)]
            np.testing.assert_allclose([x, y, difference[radius <= 2].sum()], [b.x, b.y, b.rate])
            assert np.isclose(np.hypot(x - m.x, y - m.y), b.target_distance)
            assert np.isclose(np.hypot(x - m.other_x, y - m.other_y), b.neighbor_distance)
            assert b.target_distance < min(1, b.neighbor_distance)
    control = pd.read_csv(ROOT / "injection.csv")
    assert len(control) == 48 and (control.score < 3).all() and (control.injected >= 3).all()


def run(archives):
    a = pd.read_csv(ROOT / "all.csv")
    assert a.sector.is_unique and set(a.sector[a.test]) == {61, 62, 63, 64, 65, 66, 67, 69}
    train = get("train", a[~a.test], archives)
    test = get("test", a[a.test], archives)
    fits = pd.read_csv(ROOT / "locked.csv")
    validation = pd.read_csv(ROOT / "validation.csv")
    old = pd.read_csv(ROOT.parent / "repeat" / "locked.csv")
    clocks = pd.concat([fits, old[(old.tic == 375033106) & (old.sign == 1)]])
    pars = ["period", "epoch", "width", "sign"]
    np.testing.assert_allclose(validation[pars], clocks[pars], rtol=1.0e-12)
    z = pd.read_csv(ROOT.parent / "sky" / "ranked.csv")
    event = z.loc[z.source_id == 5480059965377428096, "bjd"].item()
    assert abs(event - 1507.059724) * 86400 < 1
    for r in fits.itertuples():
        windows(train[abs(train.bjd - 1507.059724) > 1], r, 1)
    for r in validation.itertuples():
        windows(test, r, 2000)
    position(test, validation.iloc[0])
    print(
        "Both training fits, all 6,000 validation shifts, two image positions and 48 controls verified."
    )


if __name__ == "__main__":
    run("--zips" in sys.argv)
