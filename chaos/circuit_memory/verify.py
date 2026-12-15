"""Recount decisions from compact tables offline. Optionally replay archive prefixes."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def get(name):
    return json.loads((HERE / name).read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def validate_sources():
    for name in ("lock.json", "acquisition.json", "training_lock.json",
                 "alignment_plan.json", "alignment_lock.json"):
        for filename, sha in get(name).items():
            assert digest(HERE / filename) == sha, filename
    first, second = get("sources.json"), get("alignment_sources.json")
    assert len(first) == 84 and len(second) == 44
    assert set(first) & set(second) == {"r70_e2_m046.part", "r70_e2_m157.part"}
    for key in set(first) & set(second):
        assert first[key] == second[key]
    all_files = {**first, **second}
    assert len({v["rows_sha256"] for v in all_files.values()}) == len(all_files) == 126
    assert all(v["length"] == 262144 for v in all_files.values())
    selection = get("selection.json")
    assert digest(HERE / "features.py") == selection["features_sha256"]
    assert digest(HERE / "coarse.csv") == selection["scan_sha256"]
    scan = read("coarse.csv")
    assert [int(r["setting"]) for r in scan] == list(range(1, 102, 5))
    best = max(scan[1:-1], key=lambda v: float(v["down"]) - float(v["up"]))
    assert selection["center"] == int(best["setting"]) == 36


def verify_scores(followup):
    prefix = "alignment_" if followup else ""
    rows = read("alignment_e3.csv" if followup else "blocks.csv")
    training = read(prefix + "training.csv")
    center = 46 if followup else 36
    rules = {}
    for row in training:
        key, r = row["feature"], row["resistance"]
        up, down = map(float, [row["up"], row["down"]])
        sign, cutoff = int(row["sign"]), float(row["cutoff"])
        assert sign == int(down > up) - int(down < up)
        assert math.isclose((up + down)/2, cutoff, abs_tol=1e-10)
        rules[r, key] = sign, cutoff
        if followup:
            for branch, v in [("up", up), ("down", down)]:
                values = [float(val) for x in read("alignment_e2.csv")
                          if x["branch"] == branch and x["resistance"] == r
                          for k, val in x.items() if k == key or k.startswith(key + "_")]
                assert abs(statistics.median(values) - v) < 1e-10

    assert len(rows) == len({(x["resistance"], x["member"], x["triplet"], x["block"])
                             for x in rows}) == 384
    for x in rows:
        i = int(x["setting"])
        assert int(x["member"]) == (i if x["branch"] == "up" else 203-i)
    joint = "alignment" if followup else "lock"
    target = {}
    for row in read(prefix + "scores.csv"):
        key, site, group = row["reader"], row["triplet"], row["region"]
        sign, cutoff = rules[row["trained"], key.split("_")[0]]
        lookup = {"target": range(center-2, center+3), "inner": range(center-1, center+2),
                  "far": [center-15, center+15]}
        ids = [int(group[4:])] if group.startswith("step") else lookup[group]
        correct = 0
        for direction in ["up", "down"]:
            members = ids if direction == "up" else [203-i+int(row["offset"]) for i in ids]
            values = [float(v[key]) for v in rows if v["resistance"] == row["resistance"]
                      and v["triplet"] == site and int(v["member"]) in members]
            assert len(values) == int(row["per_branch"]) == len(ids) * 8
            n = sum((v > cutoff if sign == 1 else v < cutoff if sign == -1 else False)
                    == (direction == "down") for v in values)
            assert n == int(row[direction + "_correct"])
            correct += n
        assert abs(float(row["balanced"]) - correct / (16*len(ids))) < 1e-10
        if row["resistance"] == "70" and group == "target":
            target[site, key] = correct
    expected = [71, 75] if followup else [35, 39]
    assert [target[c, joint] for c in ["1", "4"]] == expected
    if followup:
        assert [target[c, "cosines"] for c in ["1", "4"]] == [69, 72]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--raw", action="store_true", help="replay cached prefixes without network")
    mode.add_argument("--fetch", action="store_true", help="download missing prefixes and replay")
    args = p.parse_args()
    validate_sources()
    verify_scores(False)
    verify_scores(True)
    print("Verified both designs, input inventories, thresholds and all branch counts.", flush=True)
    if args.raw or args.fetch:
        for script in ["evaluate.py", "calibration_scan.py", "alignment.py"]:
            command = [sys.executable, "-B", str(HERE / script)]
            if args.fetch and script != "calibration_scan.py":
                command.append("--fetch")
            subprocess.run(command, check=True)
        print("Verified the reduced tables against all 126 raw member prefixes.")
