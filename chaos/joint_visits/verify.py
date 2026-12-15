"""Verify the frozen sample and returned product identities with no network."""
from collections import Counter
import re
import sys
import xml.etree.ElementTree as ET

from fetch import CACHE, MANIFEST, check_lock
from select_visits import HERE, SYNC, check, read


def verify(cache=False):
    pairs = check()
    check_lock()
    expected = read(SYNC / "manifest_holdout.csv")[0].keys()
    rows = read(MANIFEST)
    assert len(rows) == len(pairs) and rows[0].keys() == expected
    names = {int(r["sector"]): r["name"] for r in read(HERE / "patterns.csv")}
    assert set(names) == {int(s["sector_b"]) for s in pairs}
    digests = set()
    size = 0
    for row, pair in zip(rows, pairs, strict=True):
        assert row["TICID"] == pair["TICID"] and row["sector"] == pair["sector_b"]
        if row["status"] != "ok":
            assert row["status"] and not row["sha256"]
            continue
        tic, sector = int(row["TICID"]), int(row["sector"])
        assert (row["camera"], row["ccd"]) == (pair["Camera"], pair["CCD"])
        assert int(row["last_cadence"]) - int(row["first_cadence"]) + 1 >= int(row["n"]) > 0
        assert re.fullmatch("[0-9a-f]{64}", row["sha256"])
        assert row["sha256"] not in digests and int(row["size"]) > 0
        digests.add(row["sha256"])
        size += int(row["size"])
        ident = f"{tic:016d}"
        prefix = "/".join(ident[i:i+4] for i in range(0, 16, 4))
        directory = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{sector:04d}/{prefix}/"
        assert row["url"] == directory + names[sector].format(tic=ident)
        if cache:
            import numpy as np
            with np.load(CACHE / f"lc_{tic}_{sector}.npz", allow_pickle=False) as data:
                for k in ("TICID", "sector", "camera", "ccd", "n", "sha256", "url", "size"):
                    assert str(data[k].item()) == row[k]
                for k in ("time", "cad", "flag", "pdc", "sap", "background"):
                    assert data[k].shape == (int(row["n"]),)
    missing = [(r["TICID"], r["sector"], r["status"]) for r in rows if r["status"] != "ok"]
    assert missing == [("408586952", "71", "not_listed")]
    listing = ET.parse(HERE / "missing.xml").getroot()
    assert listing.findtext("{*}IsTruncated") == "false"
    assert listing.findtext("{*}Prefix") == "tess/public/tid/s0071/0000/0004/0858/6952/"
    files = [x.findtext("{*}Key") for x in listing.findall("{*}Contents")]
    assert len(files) == 2 and all(name.endswith("tp.fits") for name in files)
    assert len(digests) == 271 and size == 526671360
    print(Counter(r["status"] for r in rows), size, "bytes of source FITS products")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--cache"]):
        raise SystemExit("Use verify.py [--cache] without optimization")
    verify(bool(sys.argv[1:]))
