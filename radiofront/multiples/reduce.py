"""Read peak velocities and extents from the published machine-readable tables."""

import csv
import hashlib
import re
from collections import defaultdict
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
BASE = "https://content.cld.iop.org/journals/0067-0049/275/2/20/revision1/"
SHA = {
    3: "6d56ad53fcef2aa6c484f997c7ddf751c81c5188e6c03c6007a34a18058a0485",
    7: "ab523cc8a947aec8aaae0ba805e216a8324db556a63314d447fe4d48ca978cbf",
}
BANDS = ("SiO43", "SiO86", "SiO129")


def source(number):
    filename = f"apjsad7d80t{number}_mrt.txt"
    f = HERE.parent / "scratch" / filename
    f.parent.mkdir(exist_ok=True)
    if not f.exists():
        r = requests.get(BASE + filename, timeout=(15, 60))
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest() == SHA[number]
        f.write_bytes(r.content)
    assert hashlib.sha256(f.read_bytes()).hexdigest() == SHA[number]
    return f.read_text().splitlines()


def run():
    data = defaultdict(dict)
    for row in source(3):
        band = row[:17].strip()
        if band not in BANDS:
            continue
        epoch = int(row[18:20])
        values = data[epoch]
        anchor = (row[21:27], float(row[28:33]))
        assert values.setdefault("anchor", anchor) == anchor
        assert band not in values
        peaks = [float(a) for a in re.split(r"[,\s]+", row[75:99].strip()) if a]
        values[band] = " ".join(map(str, peaks))
        if len(peaks) != len(row[34:61].strip().split(",")) and peaks:
            print("Different peak and flux counts", epoch, band)
    for row in source(7):
        if not row[:2].strip().isdigit():
            continue
        epoch = int(row[:2])
        assert data[epoch]["anchor"] == (row[3:9], float(row[10:15]))
        edges = [
            row[i:j].strip()
            for i, j in [(16, 20), (21, 25), (36, 40), (41, 45), (46, 49), (50, 54)]
        ]
        data[epoch]["edges"] = edges
    with (HERE / "lines.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "epoch",
                "yymmdd",
                "phase",
                *BANDS,
                "low43",
                "high43",
                "low86",
                "high86",
                "low129",
                "high129",
            ]
        )
        for epoch, values in sorted(data.items()):
            writer.writerow(
                [
                    epoch,
                    *values["anchor"],
                    *[values.get(q, "") for q in BANDS],
                    *values["edges"],
                ]
            )


if __name__ == "__main__":
    run()
