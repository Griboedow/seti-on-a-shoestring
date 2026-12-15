"""Reproduce the sample from compact TESS pointing metadata without light curves."""
import csv
import gzip
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SYNC = ROOT / "sync"
KEYS = ["TICID", "sector_a", "sector_b", "Camera", "CCD"]


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def save(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def discovery():
    a = read(SYNC / "manifest_discovery.csv")
    prior = {int(r["TICID"]) for r in read(SYNC / "manifest_holdout.csv")}
    available = {int(r["TICID"]): r for r in a
                 if r["status"] == "ok" and int(r["TICID"]) not in prior}
    assert len(a) == 694 and len(prior) == 248 and len(available) == 446
    return available


def extract():
    a = discovery()
    with gzip.open(SYNC / "cache/crossmatch.csv.gz", "rt", newline="") as file:
        rows = [r for r in csv.DictReader(file)
                if int(r["TICID"]) in a and int(r["sector"]) >= int(a[int(r["TICID"])]["sector"])]
    return sorted(rows, key=lambda r: (int(r["TICID"]), int(r["sector"])))


def selection(rows):
    a = discovery()
    by_star = {tic: {} for tic in a}
    for r in rows:
        tic, sector = int(r["TICID"]), int(r["sector"])
        assert sector not in by_star[tic] and sector >= int(a[tic]["sector"])
        assert 6 <= float(r["Tmag"]) <= 14
        assert float(r["separation"]) < 1 and float(r["second"]) > 20
        by_star[tic][sector] = r
    result = []
    nlater = 0
    for tic in sorted(a):
        x = int(a[tic]["sector"])
        first = by_star[tic][x]
        assert (first["Camera"], first["CCD"]) == (a[tic]["camera"], a[tic]["ccd"])
        later = [s for s, r in by_star[tic].items() if s > x and r["star"] == first["star"]]
        nlater += len(later)
        if later:
            y = max(later)
            row = by_star[tic][y]
            result.append(dict(TICID=str(tic), sector_a=str(x), sector_b=str(y),
                               Camera=row["Camera"], CCD=row["CCD"]))
    assert nlater == 1372 and len(result) == 272
    return result


def check():
    data = read(HERE / "visits.csv")
    expected = selection(data)
    assert expected == read(HERE / "selection.csv")
    other = {r["TICID"] for path in (ROOT / "facets/early_files.csv", SYNC / "manifest_controls.csv")
             for r in read(path)}
    assert all(r["TICID"] not in other for r in expected)
    print(len(data), "target-list rows,", len(expected), "distinct pairs")
    return expected


if __name__ == "__main__":
    if sys.argv[1:] == ["extract"]:
        data = extract()
        save(HERE / "visits.csv", list(data[0]), data)
        save(HERE / "selection.csv", KEYS, selection(data))
    elif sys.argv[1:]:
        raise SystemExit("Use select_visits.py [extract]")
    check()
