"""Acquire only the preselected later sectors once the optical forecast is fixed."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import sys
from types import SimpleNamespace

from select_visits import HERE, SYNC, check, read, save


FILES = ("selection.csv", "visits.csv", "select_visits.py", "fetch.py",
         "patterns.csv", "../joint_optical/lock.json", "../../sync/archive.py",
         "../../sync/metadata.py", "../../sync/manifest_discovery.csv",
         "../../sync/manifest_holdout.csv")
LOCK = HERE / "lock.json"
CACHE = HERE / "scratch"
MANIFEST = HERE / "manifest.csv"


def hashes():
    return {f: sha256((HERE / f).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for f in FILES}


def check_lock():
    if json.loads(LOCK.read_text(encoding="utf-8")) != hashes():
        raise ValueError("Check the recorded metadata and discovery lock")


def freeze():
    check()
    with LOCK.open("x", encoding="utf-8") as file:
        file.write(json.dumps(hashes(), indent=2) + "\n")


def fetch():
    check_lock()
    plan = check()
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(SYNC))
    import archive
    CACHE.mkdir(exist_ok=True)
    archive.CACHE = CACHE
    for r in read(HERE / "patterns.csv"):
        (CACHE / f"pattern_{r['sector']}.txt").write_text(r["name"], encoding="ascii")
    rows = [SimpleNamespace(TICID=int(r["TICID"]), sector=int(r["sector_b"]),
                            Camera=int(r["Camera"]), CCD=int(r["CCD"])) for r in plan]
    fields = list(read(SYNC / "manifest_holdout.csv")[0])
    complete = {}
    with ThreadPoolExecutor(max_workers=6) as pool:
        for attempt in range(3):
            batch = [r for r in rows if complete.get(r.TICID, {}).get("status") != "ok"]
            if not batch:
                break
            for j, (r, got) in enumerate(zip(batch, pool.map(archive.download, batch), strict=True), 1):
                if got["status"] == "ok":
                    assert (got["camera"], got["ccd"]) == (r.Camera, r.CCD)
                    assert (got["TICID"], got["sector"]) == (r.TICID, r.sector)
                complete[r.TICID] = got
                if j % 25 == 0 or j == len(batch):
                    save(CACHE / "progress.csv", fields, list(complete.values()))
                    print(attempt+1, j, len(batch), "complete",
                          sum(v["status"] == "ok" for v in complete.values()), flush=True)
    check_lock()
    ordered = [complete[r.TICID] for r in rows]
    if MANIFEST.exists():
        for old, new in zip(read(MANIFEST), ordered, strict=True):
            if old["status"] == "ok":
                assert old["sha256"] == new.get("sha256"), (old["TICID"], new["status"])
    save(MANIFEST, fields, ordered)


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        freeze()
    elif sys.argv[1:] == ["fetch"]:
        fetch()
    else:
        raise SystemExit("Use fetch.py fetch with the recorded lock")
