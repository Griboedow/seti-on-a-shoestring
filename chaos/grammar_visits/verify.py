"""Reconcile the compact planetary snapshot, selection and light-curve manifests."""
from collections import Counter
import csv
import json
import re
import sys

import numpy as np

from fetch import locked
from select_hosts import HERE, SCR, SYNC, check


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def cached(path, row):
    with np.load(path, allow_pickle=False) as data:
        for key in ("TICID", "sector", "camera", "ccd", "n", "sha256", "url", "size"):
            assert str(data[key].item()) == row[key]
        for key in ("time", "cad", "flag", "pdc", "sap", "background"):
            assert data[key].shape == (int(row["n"]),)
        assert np.all(np.diff(data["cad"]) > 0)


def verify(stages, cache):
    table = check()
    targets = table[table.stage == "A"]
    assert targets.pc.le(20).sum() == 33 and int(targets.planets.str.count(r"\|").sum()) == 212
    assert [int(targets.reason.str.contains(k).sum()) for k in ("multiple", "small", "moderate")] == [139, 67, 16]
    if "C" in stages:
        confirmation = json.loads((HERE / "confirmation.json").read_text())
        assert "../grammar_optical/confirm_lock.json" in confirmation
    patterns = {int(r["sector"]): r["name"] for r in read(HERE / "patterns.csv")}
    assert set(patterns) == set(table.sector)
    header = list(read(SYNC / "manifest_discovery.csv")[0])
    seen = set()
    size = 0
    for stage in stages:
        locked(stage)
        rows = read(HERE / f"{stage}.csv")
        planned = table[table.stage == stage]
        assert len(rows) == len(planned) == 182 and list(rows[0]) == header
        for r, p in zip(rows, planned.itertuples(), strict=True):
            assert (int(r["TICID"]), int(r["sector"])) == (p.TICID, p.sector)
            if r["status"] != "ok":
                assert r["status"] and not r["sha256"]
                continue
            assert (int(r["camera"]), int(r["ccd"])) == (p.Camera, p.CCD)
            assert int(r["last_cadence"]) - int(r["first_cadence"]) + 1 >= int(r["n"]) > 0
            assert re.fullmatch("[0-9a-f]{64}", r["sha256"]) and r["sha256"] not in seen
            seen.add(r["sha256"])
            ident = f"{p.TICID:016d}"
            prefix = "/".join(ident[i:i+4] for i in range(0, 16, 4))
            root = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{p.sector:04d}/{prefix}/"
            assert r["url"] == root + patterns[p.sector].format(tic=ident)
            assert int(r["size"]) > 0
            size += int(r["size"])
            if cache:
                cached(SCR / f"lc_{p.TICID}_{p.sector}.npz", r)
        print(stage, Counter(r["status"] for r in rows))
    assert len(seen) == len(stages)*182
    assert size == {"AB": 697910400, "ABC": 1056294720}[stages]
    print(len(seen), "distinct FITS digests,", size, "bytes")


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--cache", "--first-two"}:
        raise SystemExit("Use verify.py [--cache] [--first-two] without optimization")
    verify("AB" if "--first-two" in sys.argv else "ABC", "--cache" in sys.argv)
