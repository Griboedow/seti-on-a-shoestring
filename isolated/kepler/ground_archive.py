"""Stream the selected DR24 parquet files. Retain only K2 position matches."""

import json
import time
from concurrent.futures import ThreadPoolExecutor
from hashlib import md5

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from sources import QUADS, ROOT, SCR, cached, fetch, save

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
BASE = "https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/"
PSF = SCR / "palomar"
KEYS = [
    "objectid",
    "filterid",
    "fieldid",
    "rcid",
    "objra",
    "objdec",
    "hmjd",
    "mag",
    "magerr",
    "catflags",
]
CAT = [
    "epic",
    "campaign",
    "oid",
    "file",
    "ra",
    "dec",
    "distance",
    "all",
    "season",
    "clean",
    "median",
    "sigma",
]
DET = ["epic", "campaign", "oid", "hmjd", "mag", "err", "flags"]


def path(row, color):
    f = row.field
    return f"{f // 1000}/field{f:06d}/ztf_{f:06d}_z{color}_c{row.ccdid:02d}_q{row.qid}_dr24.parquet"


def jobs():
    lookup = ROOT.parent / "palomar/scratch/csum"
    if not lookup.exists():
        lookup = cached("ztf_checksums", BASE + "checksum.md5")
    hashes = {
        line.split()[1].lstrip("./"): line.split()[0]
        for line in lookup.read_text().splitlines()
        if line
    }
    frames = pd.read_csv(ROOT / "frames.csv.gz")
    scheduled = pd.read_csv(ROOT / "scheduled.csv.gz")
    stars = pd.read_csv(ROOT / "stars.csv.gz")
    d = scheduled.merge(frames, on=["pid", "campaign"]).merge(stars, on=["campaign", "epic"])
    t = pd.read_csv(ROOT / "tiles.csv").query("rank<=80").sort_values(["rank", "campaign"])
    chunks = dict(tuple(d.groupby(QUADS)))
    work = []
    for row in t.itertuples():
        key = (row.field, row.ccdid, row.qid)
        block = chunks[key]
        for c, code in [("g", 1), ("r", 2)]:
            candidates = block[block.fid.eq(code)]
            if not len(candidates):
                continue
            targets = candidates.drop_duplicates("epic").copy()
            stem = path(row, c)
            work.append(
                (stem, hashes.get(stem), targets, candidates.obsjd.min(), candidates.obsjd.max())
            )
    return work


def measure(stem, data, k, t0, t1):
    """Match small cones. Use nearest sky position per exposure downstream."""
    cos = np.cos(np.deg2rad(k.dec.mean()))
    tree = cKDTree(np.column_stack([k.ra * cos, k.dec]))
    catalog, det = [], []
    parquet = pq.ParquetFile(pa.BufferReader(data))
    for batch in parquet.iter_batches(columns=KEYS, batch_size=512, use_threads=False):
        ra = batch.column("objra").to_numpy()
        dec = batch.column("objdec").to_numpy()
        distance, idx = tree.query(
            np.column_stack([ra * cos, dec]), distance_upper_bound=1.53 / 3600
        )
        for loc in np.flatnonzero(distance <= 1.53 / 3600):
            r = k.iloc[idx[loc]]
            sep = np.hypot((ra[loc] - r.ra) * np.cos(np.deg2rad(r.dec)), dec[loc] - r.dec) * 3600
            if sep > 1.5:
                continue
            oid = batch.column("objectid")[loc].as_py()
            hmjd, m, e, q = [np.array(batch.column(col)[loc].as_py()) for col in KEYS[-4:]]
            keep = (q == 0) & (e > 0) & (e <= 0.10) & (m > 12.5) & (m < 21) & np.isfinite(hmjd)
            baseline = float(np.median(m[keep])) if keep.any() else np.nan
            rms = (
                1.4826 * np.median(np.abs(10 ** (-0.4 * (m[keep] - baseline)) - 1))
                if keep.any()
                else np.nan
            )
            near = (hmjd >= t0 - 2400000.52) & (hmjd <= t1 - 2400000.48)
            catalog.append(
                [
                    int(r.epic),
                    int(r.campaign),
                    oid,
                    stem,
                    float(ra[loc]),
                    float(dec[loc]),
                    sep,
                    len(m),
                    near.sum(),
                    keep.sum(),
                    baseline,
                    rms,
                ]
            )
            for j in np.flatnonzero(near):
                det.append([int(r.epic), int(r.campaign), oid, hmjd[j], m[j], e[j], q[j]])
    return pd.DataFrame(catalog, columns=CAT), pd.DataFrame(det, columns=DET)


def transfer(item):
    stem, digest, k, t0, t1 = item
    tag = stem.rsplit("/", 1)[1]
    record = PSF / (tag + ".json")
    tmp = PSF / (tag + ".tmp")
    if record.exists():
        return json.loads(record.read_text())
    row = {"file": stem, "md5": digest, "stars": len(k), "error": "", "bytes": 0, "matches": 0}
    if not digest:
        return {**row, "error": "Not in the DR24 checksum list"}
    try:
        time.sleep(0.5)
        data = fetch(BASE + stem, 180)
        assert md5(data).hexdigest() == digest
        catalog, points = measure(stem, data, k, t0, t1)
        catalog.to_csv(PSF / (tag + ".cat"), index=False)
        points.to_csv(PSF / (tag + ".det"), index=False)
        row.update(bytes=len(data), matches=len(catalog))
        tmp.write_text(json.dumps(row))
        tmp.replace(record)
    except (OSError, ValueError, KeyError, EOFError, AssertionError, RuntimeError) as exc:
        row["error"] = str(exc)[:220] or type(exc).__name__
        print(tag, row["error"], flush=True)
    return row


def main():
    PSF.mkdir(exist_ok=True)
    work = jobs()
    print(
        len(work),
        "tiles including filter split",
        sum(not i[1] for i in work),
        "unlisted",
        flush=True,
    )
    start = time.monotonic()
    report = []
    with ThreadPoolExecutor(2) as pool:
        for i, row in enumerate(pool.map(transfer, work), 1):
            report.append(row)
            if i % 10 == 0 or i < 4:
                print(
                    i,
                    row["file"],
                    row["bytes"],
                    row["matches"],
                    round(time.monotonic() - start, 1),
                    flush=True,
                )
    manifest = pd.DataFrame(report)
    save(manifest, "ztf_files.csv")
    for ext, name in [("cat", "objects"), ("det", "detections")]:
        parts = []
        for f in manifest[manifest.bytes > 0].file:
            frame = pd.read_csv(PSF / (f.rsplit("/", 1)[1] + "." + ext))
            if len(frame):
                parts.append(frame)
        table = pd.concat(parts, ignore_index=True).sort_values(["campaign", "epic", "oid"])
        save(table, name + ".csv.gz")
        print(name, len(table), table.epic.nunique(), flush=True)


if __name__ == "__main__":
    main()
