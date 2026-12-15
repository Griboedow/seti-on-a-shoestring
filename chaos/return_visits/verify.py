"""Reconcile the independent flare catalogue, acquisition stages, and product identities."""
import csv
import json
import re
import sys

import numpy as np

from select_flares import HERE, SCR, SYNC, check
from fetch import CHECKPOINT, loader


def rows(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def local(r):
    path = SCR / f"lc_{r['TICID']}_{r['sector']}.npz"
    with np.load(path, allow_pickle=False) as data:
        for key in ("TICID", "sector", "camera", "ccd", "n", "sha256", "url", "size"):
            assert str(data[key].item()) == r[key]
        for key in ("time", "cad", "flag", "pdc", "sap", "background"):
            assert data[key].shape == (int(r["n"]),)
        assert np.all(np.diff(data["cad"]) > 0)


def main(stages, cache):
    plan = check()
    stars = plan[plan.stage == "A"]
    assert stars.Nout.median() == 9 and stars.Prot.notna().sum() == 114
    assert np.isclose(stars.Amp_max.median(), .315685)
    span = plan.pivot(index="TICID", columns="stage", values="mid_btjd")
    assert round((span.C-span.A).median()) == 2337
    assert plan.sector.min() > 2
    if "C" in stages:
        assert CHECKPOINT in json.loads((HERE / "confirmation.json").read_text())
    header = list(rows(SYNC / "manifest_discovery.csv")[0])
    patterns = {int(r["sector"]): r["name"] for r in rows(HERE / "patterns.csv")}
    assert set(patterns) == set(plan.sector)
    seen = set()
    total = 0
    for stage in stages:
        loader.locked(stage)
        table = rows(HERE / f"{stage}.csv")
        selected = plan[plan.stage == stage]
        assert len(table) == len(selected) == 138 and list(table[0]) == header
        ok = 0
        for r, p in zip(table, selected.itertuples(), strict=True):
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
            total += int(r["size"])
            ok += 1
            if cache:
                local(r)
        print(stage, ok, "available of", len(table))
    assert len(seen) == len(stages)*138
    assert total == {"AB": 546992640, "ABC": 823988160}[stages]
    print(len(seen), "distinct FITS digests,", total, "bytes")


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--cache", "--first-two"}:
        raise SystemExit("Use verify.py [--cache] [--first-two] without optimization")
    main("AB" if "--first-two" in sys.argv else "ABC", "--cache" in sys.argv)
