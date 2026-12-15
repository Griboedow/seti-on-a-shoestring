"""Freeze one discovery rule per X-ray binary, then score both later epochs."""
import csv
import hashlib
import json
import sys

import numpy as np

from archive_rxte import HERE, SCR, NAMES, save
from receiver import learn, validate

INPUTS = ("plan.md", "archive_rxte.py", "mirror.py", "manifest.csv", "receiver.py", "survey.py",
          "inject.py", "discovery.csv", "tables.json")
LOCK = HERE / "lock.json"


def read(name):
    with (HERE / name).open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def hashes():
    return {f: hashlib.sha256((HERE / f).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for f in INPUTS}


def check():
    if json.loads(LOCK.read_text()) != hashes():
        raise ValueError("Check the fixed analysis and discovery files")


def data():
    for star, meta in zip(NAMES, read("manifest.csv"), strict=True):
        assert star == meta["star"]
        x = np.load(SCR / f"{star}.npy", allow_pickle=False)
        assert hashlib.sha256(x.astype("<f8").tobytes()).hexdigest() == meta["reduced"]
        yield star, x


def store(name, rows):
    keys = dict.fromkeys(k for row in rows for k in row)
    save(HERE / name, [{**keys, **r} for r in rows])


def discover():
    records, models = [], {}
    for star, x in data():
        r, m = learn(x[0])
        records.append(dict(star=star, epoch="A", **r))
        models[star] = m
    store("discovery.csv", records)
    (HERE / "tables.json").write_text(json.dumps(models, allow_nan=False, separators=(",", ":"))+"\n")
    if not LOCK.exists():
        LOCK.write_text(json.dumps(hashes(), indent=2)+"\n")
    check()


def later():
    check()
    models = json.loads((HERE / "tables.json").read_text())
    records = []
    for star, x in data():
        for i in (1, 2):
            records.append(dict(star=star, epoch="ABC"[i], **validate(x[i], i, models[star])))
    store("validation.csv", records)


if __name__ == "__main__":
    if sys.argv[1:] == ["discover"]:
        discover()
    elif sys.argv[1:] == ["validate"]:
        later()
    else:
        raise SystemExit("Use survey.py discover, then survey.py validate")
