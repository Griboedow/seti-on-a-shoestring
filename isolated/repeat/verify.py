"""Recount all reserved events and phase ranks directly from the released apertures."""

import hashlib
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def data(split, sectors, archives):
    raw = pd.read_csv(ROOT / f"{split}.csv.gz")
    info = pd.read_csv(ROOT / f"{split}_files.csv")
    batch = set(zip(sectors.tic, sectors.sector))
    assert batch == set(zip(info.tic, info.sector)) == set(zip(raw.tic, raw.sector))
    assert len(info) == len(batch) and not raw.duplicated(["sector", "tic", "index"]).any()
    assert (sectors.sector != sectors.discovery).all()
    for r in info.itertuples():
        g = raw[(raw.tic == r.tic) & (raw.sector == r.sector)]
        assert len(g) == r.usable and g.bjd.is_monotonic_increasing
        assert g["index"].between(0, r.rows - 1).all()
        if archives:
            from download import path

            with zipfile.ZipFile(path(r)) as z:
                assert hashlib.sha256(z.read(r.product)).hexdigest() == r.sha256
    print(split, len(info), "cutouts", len(raw), "measurements")
    return raw


def normalize(g):
    group = []
    for _, d in g.groupby("sector"):
        t = d.bjd.to_numpy()
        valid = np.zeros(len(t), bool)
        valid[12:-12] = (t[12:-12] - t[:-24] < 0.31) & (t[24:] - t[12:-12] < 0.31)
        cols = [t[valid]]
        for k in ("large", "small"):
            a = d[k].to_numpy()
            err = d[k + "_error"].to_numpy()
            windows = np.lib.stride_tricks.sliding_window_view(
                np.pad(a, 24, constant_values=np.nan), 49
            )
            signal = np.nanmedian(windows[valid], axis=1) - a[valid]
            scale = max(np.median(np.abs(signal - np.median(signal))) * 1.4826, np.median(err))
            cols.append(np.clip(signal / np.maximum(err[valid], scale), -20, 20))
        group.append(np.column_stack(cols))
    return np.concatenate(group).T


def recount(data, r, offset):
    t, a, b = data
    p = r.period
    dt = t - (r.epoch + p * offset)
    near = np.abs((dt + 0.5 * p) % p - 0.5 * p) <= 0.5 * r.width
    cycles = np.floor(dt[near] / p + 0.5).astype(int)
    z = np.column_stack((a[near], b[near])) * r.sign
    if not len(cycles):
        return 0, 0, np.nan
    tested = hits = 0
    for cycle in set(cycles):
        part = z[cycles == cycle]
        if len(part) >= 2:
            tested += 1
            hits += int(min(part.sum(axis=0)) >= 3 * np.sqrt(len(part)))
    return tested, hits, min(z.sum(axis=0)) / np.sqrt(len(z))


def run(archives):
    sec = pd.read_csv(ROOT / "sectors.csv")
    assert not sec.duplicated(["tic", "sector"]).any()
    assert (sec.groupby("tic").test.sum() == 3).all()
    data("train", sec[~sec.test], archives)
    raw = data("test", sec[sec.test], archives)
    fit = pd.read_csv(ROOT / "locked.csv").set_index(["tic", "sign"])
    result = pd.read_csv(ROOT / "validation.csv")
    assert set(zip(result.tic, result.sign)) == set(fit.index)
    targets = pd.concat(
        [pd.read_csv(ROOT.parent / d / "ranked.csv") for d in ("sky", "january")]
    ).set_index("source_id")
    for tic, g in raw.groupby("tic"):
        norm = normalize(g)
        sid = sec.loc[sec.tic == tic, "source_id"].unique().item()
        for r in result[result.tic == tic].itertuples():
            base = fit.loc[(tic, r.sign)]
            np.testing.assert_allclose(
                [r.period, r.epoch, r.width], base[["period", "epoch", "width"]], rtol=1e-12
            )
            dt = targets.loc[sid, "bjd"] - base.epoch
            offset = (dt - round(dt / base.period) * base.period) * 24
            assert np.isclose(offset, r.dt_hours) and r.gaia_match == (
                abs(offset) <= base.width * 24
            )
            covered, hits, score = recount(norm, r, 0.0)
            assert (covered, hits) == (r.conjunctions, r.supported) and np.isclose(score, r.score)
            grid = [recount(norm, r, i / 1000) for i in range(1000)]
            other = np.array([v for n, _, v in grid if n >= 2])
            assert len(other) == r.translations
            upper = np.mean(other >= score - 1.0e-10) if covered >= 2 else np.nan
            assert np.isclose(upper, r.upper, equal_nan=True)
            assert r.passed == (hits >= 2 and score >= 5 and len(other) >= 500 and upper < 0.01)
            print(tic, r.sign, hits, "of", covered, "rank", round(upper, 5))
    images = pd.read_csv(ROOT / "imaging.csv")
    events = pd.read_csv(ROOT / "conjunctions.csv")
    assert images.supported.sum() == events[events.sign == 1].support.sum() == 8
    assert (images.loc[images.supported, "offset"] < 0.336).all()
    print("All seven signed forecasts and 7,000 time shifts agree.")


if __name__ == "__main__":
    run("--zips" in sys.argv)
