"""Acquire preselected TESS light curves in order, preserving failed rows."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import csv
import json
import sys

from select_hosts import HERE, SCR, SYNC, check

INPUTS = ("plans.md", "metadata.py", "select_hosts.py", "fetch.py", "sources.json",
          "selection.csv", "patterns.csv", "planets.csv.gz", "pointings.csv.gz",
          "../joint_optical/forecast.csv", "../../sync/source_hashes.json",
          "../../sync/spans.csv", "../../sync/metadata.py", "../../sync/archive.py")


def hashes(names):
    out = {}
    for name in names:
        b = (HERE / name).read_bytes()
        if not name.endswith(".gz"):
            b = b.replace(b"\r\n", b"\n")
        out[name] = sha256(b).hexdigest()
    return out


def locked(stage):
    names = list(INPUTS)
    if stage == "C":
        names += ["A.csv", "B.csv", "lock.json"]
        path = HERE / "confirmation.json"
    else:
        path = HERE / "lock.json"
    expected = json.loads(path.read_text(encoding="utf-8"))
    if stage == "C":
        assert len(expected) == len(names)+1
        names += [k for k in expected if k not in names]
    if expected != hashes(names):
        raise ValueError(f"Check the acquisition lock for stage {stage}")


def freeze(relative=None):
    names = list(INPUTS)
    path = HERE / "lock.json"
    if relative is not None:
        locked("A")
        assert (HERE / relative).resolve().is_relative_to(HERE.parent)
        names += ["A.csv", "B.csv", "lock.json", relative]
        path = HERE / "confirmation.json"
    values = hashes(names)
    with path.open("x", encoding="utf-8") as file:
        file.write(json.dumps(values, indent=2)+"\n")


def acquire(stage, plan):
    locked(stage)
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(SYNC))
    import archive
    archive.CACHE = SCR
    SCR.mkdir(exist_ok=True)
    with (HERE / "patterns.csv").open(newline="") as file:
        for r in csv.DictReader(file):
            (SCR / f"pattern_{r['sector']}.txt").write_text(r["name"], encoding="ascii")
    with (SYNC / "manifest_discovery.csv").open(newline="") as file:
        header = next(csv.reader(file))
    rows = list(plan[plan.stage == stage].itertuples())
    records = {}
    with ThreadPoolExecutor(max_workers=6) as pool:
        for attempt in range(3):
            todo = [r for r in rows if records.get(r.TICID, {}).get("status") != "ok"]
            if not todo:
                break
            for i, (r, got) in enumerate(zip(todo, pool.map(archive.download, todo), strict=True), 1):
                if got["status"] == "ok":
                    assert (got["camera"], got["ccd"]) == (r.Camera, r.CCD)
                    assert (got["TICID"], got["sector"]) == (r.TICID, r.sector)
                records[r.TICID] = got
                if i % 40 == 0 or i == len(todo):
                    print(stage, attempt+1, i, len(todo), "complete",
                          sum(v["status"] == "ok" for v in records.values()), flush=True)
    locked(stage)
    dest = HERE / f"{stage}.csv"
    table = [records[r.TICID] for r in rows]
    if dest.exists():
        with dest.open(newline="") as file:
            for old, new in zip(csv.DictReader(file), table, strict=True):
                if old["status"] == "ok":
                    assert old["sha256"] == new.get("sha256"), (old["TICID"], new["status"])
        return
    with dest.open("x", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=header, lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)


if __name__ == "__main__":
    args = sys.argv[1:]
    plan = check()
    if args == ["freeze"]:
        freeze()
    elif len(args) == 2 and args[0] == "reserve":
        freeze(args[1])
    elif args in (["A"], ["B"], ["A", "B"], ["C"]):
        for s in args:
            acquire(s, plan)
    else:
        raise SystemExit("Replay with fetch.py A B, then fetch.py C")
