"""Offline schedule and product audit, optionally checking cached identities."""
from collections import Counter
import re
import sys

from fetch import MANIFEST, locked
from select_epochs import HERE, PRIOR, SCR, SYNC, TARGETS, check, read


def cached(row):
    import numpy as np
    with np.load(SCR / f"lc_{row['TICID']}_{row['sector']}.npz", allow_pickle=False) as data:
        for key in ("TICID", "sector", "camera", "ccd", "n", "sha256", "url", "size"):
            assert str(data[key].item()) == row[key]
        for key in ("time", "cad", "flag", "pdc", "sap", "background"):
            assert data[key].shape == (int(row["n"]),)
        assert np.all(np.diff(data["cad"]) > 0)


def verify(cache):
    locked()
    plan = check()
    table = read(MANIFEST)
    assert list(table[0]) == list(read(SYNC / "manifest_discovery.csv")[0])
    patterns = {r["sector"]: r["name"] for r in read(HERE / "patterns.csv")}
    previous = {r["sha256"] for s in "ABC" for r in read(PRIOR / f"{s}.csv")}
    seen = set()
    size = 0
    ok = Counter()
    for r, p in zip(table, plan, strict=True):
        assert (r["TICID"], r["sector"]) == (p["TICID"], p["sector"])
        if r["status"] != "ok":
            assert r["status"] and not r["sha256"]
            continue
        assert (r["camera"], r["ccd"]) == (p["Camera"], p["CCD"])
        assert int(r["last_cadence"]) - int(r["first_cadence"]) + 1 >= int(r["n"]) > 0
        assert re.fullmatch("[0-9a-f]{64}", r["sha256"])
        assert r["sha256"] not in previous and r["sha256"] not in seen
        seen.add(r["sha256"])
        ident = r["TICID"].zfill(16)
        prefix = "/".join(ident[i:i+4] for i in range(0, 16, 4))
        directory = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{int(r['sector']):04d}/{prefix}/"
        assert r["url"] == directory + patterns[r["sector"]].format(tic=ident)
        assert int(r["size"]) > 0
        size += int(r["size"])
        ok[int(r["TICID"])] += 1
        if cache:
            cached(r)
    assert ok == TARGETS and size == 107409600
    print(ok, "available,", size, "bytes")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--cache"]):
        raise SystemExit("Use verify.py [--cache] without optimization")
    verify(bool(sys.argv[1:]))
