"""Pack only extra TESScut pixels, with quality and timestamps for the full sectors."""

import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parents[1] / "isolated" / "baseline"
sys.path.insert(0, str(OLD.parent / "sky"))
from cutouts import product

SEPARATIONS = (10, 60, 120)
BLOCK = 10


def controls():
    table = OLD / "equal.csv"
    assert (
        hashlib.sha256(table.read_bytes()).hexdigest()
        == "88c2faa3b5f2b7150ec8dda16c9f20c4863a7e149752621f3b2ef2d31009ae0a"
    )
    d = pd.read_csv(table)
    q = d[d["shift"] != 0]
    assert len(q) == 92 and q.source_id.nunique() == 16
    return q


def refresh():
    """Fetch nothing. Check and reuse the original 16 archives from the baseline study."""
    files = pd.read_csv(OLD / "files.csv").set_index("source_id")
    groups = {"north": {}, "south": {}}
    controls_table = controls()
    stats = []
    for r in pd.read_csv(OLD / "ranked.csv").itertuples():
        key = f"s{r.sector}_{r.source_id}"
        path = OLD / "scratch" / (key + ".zip")
        info = files.loc[r.source_id]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == info.zip_sha256
        movie = product(r, OLD, None, True)
        t = movie["t"]
        assert len(t) == info.n
        keep = np.zeros(len(t), bool)
        for shift in controls_table.loc[controls_table.source_id == r.source_id, "shift"]:
            distance = abs(t - r.tdb - shift) * 24
            keep[np.nanargmin(distance)] = True
            for h in SEPARATIONS:
                keep |= (distance >= h) & (distance <= h + BLOCK)
        with np.load(OLD / (key + ".npz")) as stored:
            for name in ("flux", "err", "quality", "t"):
                np.testing.assert_array_equal(movie[name][stored["index"]], stored[name])
            np.testing.assert_allclose([movie["x"], movie["y"]], [stored["x"], stored["y"]])
            # Skip every frame already in the earlier sample cube.
            extra = keep.copy()
            extra[stored["index"]] = False
        region = "north" if r.dec > 0 else "south"
        cache = groups[region]
        payload = {
            "t": t,
            "q": movie["quality"],
            "index": np.where(extra)[0],
            "flux": movie["flux"][extra],
            "err": movie["err"][extra],
        }
        cache.update({f"{key}_{name}": a for name, a in payload.items()})
        stats.append(
            {
                "source_id": r.source_id,
                "sector": r.sector,
                "region": region,
                "frames": len(t),
                "required": keep.sum(),
                "existing": keep.sum() - extra.sum(),
                "extra": extra.sum(),
            }
        )
    for region, blocks in groups.items():
        np.savez_compressed(ROOT / (region + ".npz"), **blocks)
    d = pd.DataFrame(stats)
    d.to_csv(ROOT / "movies.csv", index=False)
    print(d.groupby("region")[["frames", "required", "existing", "extra"]].sum())


def read(r):
    key = f"s{r.sector}_{r.source_id}"
    region = "north" if r.dec > 0 else "south"
    with np.load(OLD / (key + ".npz")) as initial, np.load(ROOT / (region + ".npz")) as archive:
        t = archive[key + "_t"]
        q = archive[key + "_q"]
        present = np.zeros(len(t), bool)
        out = {
            "t": t,
            "quality": q,
            "x": initial["x"].item(),
            "y": initial["y"].item(),
            "present": present,
        }
        old, new = initial["index"], archive[key + "_index"]
        present[old] = True
        assert not present[new].any()
        present[new] = True
        for name in ("flux", "err"):
            frame = np.full((len(t), 21, 21), np.nan, dtype=np.float32)
            frame[old] = initial[name]
            frame[new] = archive[key + "_" + name]
            out[name] = frame
        return out


if __name__ == "__main__":
    refresh()
