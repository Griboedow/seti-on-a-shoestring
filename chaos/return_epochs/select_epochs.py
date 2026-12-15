"""Reproduce the supplemental schedule from pinned tables without opening flux."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SYNC = HERE.parents[1] / "sync"
PRIOR = HERE.parent / "return_visits"
SCR = HERE / "scratch"
TARGETS = {38586438: 30, 269762258: 4, 308451526: 22}


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def write(path, records, header=None):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=header or list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def select():
    catalog = PRIOR / "pointings.csv.gz"
    expected = json.loads((PRIOR / "sources.json").read_text())["pointings_sha256"]
    assert hashlib.sha256(gzip.decompress(catalog.read_bytes())).hexdigest() == expected
    with gzip.open(catalog, "rt", newline="") as file:
        all_visits = list(csv.DictReader(file))
    mids = {int(r["Sector"]): r["mid"] for r in read(SYNC / "spans.csv")
            if 20 <= float(r["span"]) <= 33 and float(r["days"]) >= 18}
    old = {(int(r["TICID"]), int(r["sector"])) for r in read(PRIOR / "selection.csv")}
    rows = []
    for r in all_visits:
        tic, sector = int(r["TICID"]), int(r["sector"])
        if tic not in TARGETS or (tic, sector) in old or not 3 <= sector <= 96:
            continue
        if sector in mids and float(r["Tmag"]) <= 14:
            rows.append(dict(TICID=r["TICID"], sector=r["sector"], Camera=r["Camera"],
                             CCD=r["CCD"], Tmag=r["Tmag"], mid_btjd=mids[sector]))
    rows.sort(key=lambda r: (int(r["TICID"]), int(r["sector"])))
    assert len({(r["TICID"], r["sector"]) for r in rows}) == len(rows) == sum(TARGETS.values())
    assert {t: sum(int(r["TICID"]) == t for r in rows) for t in TARGETS} == TARGETS
    return rows


def check():
    rows = select()
    assert rows == read(HERE / "selection.csv")
    assert {r["sector"] for r in rows} == {r["sector"] for r in read(HERE / "patterns.csv")}
    print("New visits per TIC", TARGETS)
    return rows


if __name__ == "__main__":
    if sys.argv[1:] == ["write"]:
        rows = select()
        write(HERE / "selection.csv", rows)
        patterns = []
        for s in sorted({int(r["sector"]) for r in rows}):
            name = (SYNC / f"cache/pattern_{s}.txt").read_text().strip()
            assert f"-s{s:04d}-" in name and "{tic}" in name and name.endswith("-s_lc.fits")
            patterns.append(dict(sector=s, name=name))
        write(HERE / "patterns.csv", patterns)
    elif sys.argv[1:]:
        raise SystemExit("Use select_epochs.py [write]")
    check()
