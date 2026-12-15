"""Audit the sample and measurement manifest offline, optionally including raw ranges."""

import csv
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rows(filename):
    with (HERE / filename).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def verify(cache=None):
    archives = rows("archives.csv")
    frame = rows("eligible.csv")
    sample = rows("sample.csv")
    records = rows("catalog.csv")
    require(len(archives) == 12 and len(frame) == 854, "Unexpected sampling frame")
    require(len(sample) == len(records) == 192, "Incomplete sample")
    require(len({x["name"] for x in sample}) == 192, "Repeated pulsar")
    require(len({x["name"] for x in frame}) == 854, "Repeated eligible pulsar")
    require(
        not {"J0835-4510", "J0953+0755"}.intersection(r["name"] for r in frame),
        "Pilot overlap",
    )
    expected = []
    for arc in archives:
        name = arc["archive"]
        group = [r for r in frame if r["archive"] == name]
        require(len(group) == int(arc["eligible"]), name)
        require(
            arc["url"]
            == "https://zenodo.org/api/records/18980772/files/" + name + "/content",
            name,
        )
        for r in group:
            start, end = int(r["start"]), int(r["end"])
            require(
                0 <= start < end <= int(arc["bytes"]) and end - start <= 14_000_000,
                r["name"],
            )
            require(768 <= int(r["rotations"]) <= 1536, r["name"])
        group.sort(
            key=lambda r: hashlib.sha256(
                ("tpa-expansion-v1/" + r["name"]).encode()
            ).hexdigest()
        )
        expected.extend(dict(r, rank=str(i + 1)) for i, r in enumerate(group[:16]))
    expected.sort(key=lambda r: (int(r["rank"]), r["archive"]))
    require(sample == expected, "Frozen sample differs from deterministic selection")
    require(
        sum(int(r["rotations"]) for r in sample) == 204849, "Unexpected rotation count"
    )
    require(
        sum(int(r["end"]) - int(r["start"]) for r in sample) == 1643894921,
        "Unexpected byte count",
    )
    accepted, rotations, seconds = 0, 0, 0.0
    for target, row in zip(sample, records):
        psr = row["name"]
        require(all(row[k] == v for k, v in target.items()), psr)
        require(re.fullmatch(r"[a-f0-9]{64}", row["sha256"]), psr)
        if cache is not None:
            data = (cache / (psr + ".segment")).read_bytes()
            require(hashlib.sha256(data).hexdigest() == row["sha256"], psr)
        if row["status"] == "ok":
            accepted += 1
            rotations += int(row["rotations"])
            seconds += int(row["rotations"]) * float(row["period_s"])
            require(float(row["period_s"]) > 0, psr)
            for label in ("on", "off"):
                windows = json.loads(row[label])
                require(windows and all(len(w) == 2 for w in windows), psr)
        else:
            require(row["status"] == "excluded" and row["reason"], psr)
    print(
        f"Verified {len(sample)} selected pulsars, {accepted} valid stacks, "
        f"{rotations} valid rotations, approximately {seconds / 3600:.3f} hours"
    )
    if cache is not None:
        print(f"Matched all {len(records)} archived SHA-256 digests.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
