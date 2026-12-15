"""Freeze the original baseband-index sample or reproduce its selection from a saved JSON response."""

import csv
import hashlib
import json
import re
import sys
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
QUERY = "https://seti.berkeley.edu/opendata/api/query-files?" + urlencode(
    {
        "target": "",
        "file-types": "baseband data",
        "freq-start": 1050,
        "freq-end": 1500,
        "limit": 30000,
    }
)


def select(content):
    data = json.loads(content)["data"]
    rows = [
        r
        for r in data
        if r["url"].endswith(".0000.raw")
        and "_2bit_guppi_" in r["url"]
        and r["size"] == 4232871936
        and r["center_freq"] == 1406.25
        and r["telescope"] == "GBT"
        and re.fullmatch(r"HIP[0-9]+(?:_OFF)?", r["target"].strip())
    ]
    candidates = sorted({r["target"].strip().split("_")[0] for r in rows})
    chosen = []
    rejected = {}
    for star in candidates:
        sets = [
            sorted(
                [r for r in rows if r["target"].strip() == star + suffix],
                key=lambda x: (x["mjd"], x["id"]),
            )
            for suffix in ("", "_OFF")
        ]
        if min(map(len, sets)) < 2:
            rejected[star] = list(map(len, sets))
            continue
        for direction, group in zip(("ON", "OFF"), sets):
            for visit, r in enumerate(group[:2], 1):
                chosen.append(
                    dict(
                        star=star,
                        direction=direction,
                        visit=visit,
                        **{
                            k: r[k]
                            for k in (
                                "id",
                                "mjd",
                                "ra",
                                "decl",
                                "size",
                                "md5sum",
                                "url",
                            )
                        },
                    )
                )
    info = {
        "query": QUERY,
        "entries": len(data),
        "snapshot_sha256": hashlib.sha256(content).hexdigest(),
        "eligible_stars": len(chosen) // 4,
        "scans": len(chosen),
        "insufficient_on_off_counts": rejected,
    }
    return chosen, info


if __name__ == "__main__":
    data = (
        Path(sys.argv[1]).read_bytes()
        if len(sys.argv) > 1
        else urlopen(QUERY, timeout=60).read()
    )
    chosen, info = select(data)
    if (HERE / "sample.csv").exists():
        assert list(csv.DictReader((HERE / "sample.csv").open())) == [
            {k: str(v) for k, v in r.items()} for r in chosen
        ]
    else:
        with (HERE / "sample.csv").open("w", encoding="utf-8", newline="") as out:
            w = csv.DictWriter(out, fieldnames=chosen[0], lineterminator="\n")
            w.writeheader()
            w.writerows(chosen)
        (HERE / "selection.json").write_text(json.dumps(info, indent=2) + "\n")
    print(info)
