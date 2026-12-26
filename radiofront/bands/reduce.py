"""Retain fits and responses to two injected delay spectra per eligible visit."""

import io
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from fetch import source

FLAGS = ("L-wide_PUPPI", "Rcvr1_2_GUPPI")
BANDS = ((1160, 1390), (1450, 1680))
FREQ = 1420.40575177
PITCHES = (FREQ / 16, FREQ / 12, FREQ / 20, 100.0)
DATA = "NANOGrav15yr_PulsarTiming_v2.1.0.tar.gz"
DIGEST = "91476bf20d4c8baa9f5ad39c6e114b581478a5a7e269876489cafc8f62c5708f"


def basis(freq, pitch):
    angle = 2 * np.pi * freq / pitch
    return np.column_stack((np.cos(angle), np.sin(angle)))


def fit(rows):
    _, freq, y, sigma = rows.T
    if len(rows) < 12 or np.ptp(freq) < 175:
        return None
    d = (1420 / freq) ** 2
    w = 1 / np.maximum(sigma, 0.5 * np.median(sigma))
    signal = np.column_stack((y, basis(freq, PITCHES[0]), basis(freq, PITCHES[-1])))
    out = []
    for pitch in PITCHES:
        x = np.column_stack((np.ones_like(d), d, d * d, basis(freq, pitch)))
        beta, _, rank, s = np.linalg.lstsq(
            x * w[:, None], signal * w[:, None], rcond=None
        )
        if rank < 5 or s[0] > 1e5 * s[-1]:
            return None
        out.append(beta[-2:])
    # The common delay term is absorbed by the intercept for every visit.
    return np.stack(out)


def table(content):
    labels = content.splitlines()[2]
    cols = ["time", "freq", "delay", "sigma", "chi", "flag"]
    if b"white_residual" in labels:
        cols.insert(3, "white")
    t = pd.read_csv(io.BytesIO(content), sep=r"\s+", comment="#", names=cols)
    assert t.shape[1] == len(cols) and t.flag.notna().all()
    return t


def choose(data):
    data = data[np.all(np.isfinite(data), axis=1) & (data[:, 3] > 0)]
    data = data[np.argsort(data[:, 0], kind="stable")]
    groups = np.split(data, 1 + np.flatnonzero(np.diff(data[:, 0]) * 86400 > 5))
    taken = set()
    for block in groups:
        t = block[0, 0]
        if int(t) in taken:
            continue
        sides = [
            block[(block[:, 1] >= low) & (block[:, 1] <= high)] for low, high in BANDS
        ]
        if min(map(len, sides)) < 12:
            continue
        beta = [fit(x) for x in sides]
        if any(x is None for x in beta):
            continue
        taken.add(int(t))
        yield t, sides, np.stack(beta)


def pair(groups):
    first = None
    for g in groups:
        if first is None:
            first = g
        elif g[0] - first[0] >= 7:
            yield first
            yield g
            first = None


def build():
    archive = source(16051178, DATA, DIGEST)
    stacks, inventory, visits = {}, {}, []
    with tarfile.open(archive, mode="r|gz") as t:
        for record in t:
            if not record.name.endswith("_nb.full.res"):
                continue
            star = Path(record.name).name.split("_")[0]
            tabledata = table(t.extractfile(record).read())
            for flag in FLAGS:
                key = star + "_" + flag
                data = tabledata.loc[
                    tabledata.flag == flag, ["time", "freq", "delay", "sigma"]
                ].to_numpy()
                if not len(data):
                    continue
                groups = list(choose(data))
                retained = list(pair(groups))
                stats = {
                    "star": star,
                    "receiver": flag,
                    "rows": len(data),
                    "days": len(groups),
                    "pairs": len(retained) // 2,
                    "eligible": int(len(retained) >= 32),
                }
                assert key not in inventory
                inventory[key] = stats
                if len(retained) < 32:
                    continue
                stacks[key] = np.stack([b for _, _, b in retained])
                stats["scale_us"] = np.median(
                    np.concatenate(
                        [side[:, 3] for _, sides, _ in retained for side in sides]
                    )
                )
                for i, (time, sides, b) in enumerate(retained):
                    visits.append(
                        {
                            "system": key,
                            "index": i,
                            "mjd": time,
                            "low": len(sides[0]),
                            "high": len(sides[1]),
                        }
                    )
    stats = pd.DataFrame([inventory[k] for k in sorted(inventory)])
    counts = pd.DataFrame(visits).sort_values(["system", "index"])
    print(stats.groupby("receiver")[["rows", "days", "pairs", "eligible"]].sum())
    print(
        len(stacks),
        "admitted,",
        len(counts),
        "visits",
        counts["low"].sum() + counts["high"].sum(),
        "rows",
    )
    stats.to_csv(HERE / "sample.csv", index=False)
    counts.to_csv(HERE / "visits.csv", index=False)
    np.savez_compressed(HERE / "fits.npz", **{k: stacks[k] for k in sorted(stacks)})


if __name__ == "__main__":
    build()
