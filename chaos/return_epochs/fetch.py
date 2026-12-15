"""Verify the analysis checkpoint, then retrieve the remaining public light curves."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import sys
from types import SimpleNamespace

from select_epochs import HERE, SCR, SYNC, check, read, write

LOCK = HERE / "lock.json"
MANIFEST = HERE / "manifest.csv"
FILES = ("plan.md", "selection.csv", "patterns.csv", "select_epochs.py", "fetch.py",
         "../return_visits/pointings.csv.gz", "../return_visits/sources.json",
         "../return_visits/selection.csv", "../../sync/spans.csv", "../../sync/archive.py",
         "../../sync/metadata.py", "../return_optical/epochs_lock.json")


def hashes():
    result = {}
    for name in FILES:
        b = (HERE / name).read_bytes()
        if not name.endswith(".gz"):
            b = b.replace(b"\r\n", b"\n")
        result[name] = sha256(b).hexdigest()
    return result


def locked():
    if json.loads(LOCK.read_text()) != hashes():
        raise ValueError("Check acquisition and scoring inputs")


def freeze():
    check()
    values = hashes()
    with LOCK.open("x", encoding="utf-8") as file:
        file.write(json.dumps(values, indent=2)+"\n")


def retrieve():
    locked()
    plan = check()
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(SYNC))
    import archive
    SCR.mkdir(exist_ok=True)
    archive.CACHE = SCR
    for r in read(HERE / "patterns.csv"):
        (SCR / f"pattern_{r['sector']}.txt").write_text(r["name"], encoding="ascii")
    keys = ("TICID", "sector", "Camera", "CCD")
    visits = [SimpleNamespace(**{key: int(r[key]) for key in keys}) for r in plan]
    results = {}
    with ThreadPoolExecutor(max_workers=6) as pool:
        for attempt in range(3):
            batch = [s for s in visits if results.get((s.TICID, s.sector), {}).get("status") != "ok"]
            if not batch:
                break
            for i, (s, r) in enumerate(zip(batch, pool.map(archive.download, batch), strict=True), 1):
                if r["status"] == "ok":
                    assert (r["TICID"], r["sector"]) == (s.TICID, s.sector)
                    assert (r["camera"], r["ccd"]) == (s.Camera, s.CCD)
                results[s.TICID, s.sector] = r
                if i % 20 == 0 or i == len(batch):
                    print(attempt+1, i, len(batch), "complete",
                          sum(v["status"] == "ok" for v in results.values()), flush=True)
    locked()
    ordered = [results[r.TICID, r.sector] for r in visits]
    if MANIFEST.exists():
        for old, new in zip(read(MANIFEST), ordered, strict=True):
            if old["status"] == "ok":
                assert old["sha256"] == new.get("sha256"), (old["TICID"], old["sector"])
        return
    write(MANIFEST, ordered, list(read(SYNC / "manifest_discovery.csv")[0]))


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        freeze()
    elif sys.argv[1:] == ["fetch"]:
        retrieve()
    else:
        raise SystemExit("Use fetch.py fetch with the recorded lock")
