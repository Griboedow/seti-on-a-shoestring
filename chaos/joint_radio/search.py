"""Make one prediction per available frequency tile, then score separate visits."""
from collections import Counter
import json
import sys
import numpy as np

from inputs import HERE, CACHE, digest, power, read, save, schedule
from receiver import combine, discover, later

SOURCES = ("protocol.md", "selection.md", "inputs.py", "search.py", "receiver.py", "simulate.py",
           "forecast.csv", "models.json", "../collect.py", "../pairs.py", "../archive.csv",
           "../manifest.csv", "../extension/archive.csv", "../extension/manifest.csv")
FIELDS = ("period", "power", "off", "gain", "backward", "error", "balance", "symbols",
          "clock", "law", "code", "joint")


def hashes():
    return {f: digest(HERE/f) for f in SOURCES}


def locked():
    if hashes() != json.loads((HERE/"lock.json").read_text()):
        raise ValueError("Method or forecast differs from the original lock")


def item(group, tile, star, scan, score):
    return dict(group=group, tile=tile, star=star, scan=scan, usable=int(score is not None),
                **{k: score[k] if score else "" for k in FIELDS})


def reduction(files, manifest=None):
    arrays = []
    for row in files:
        dest = CACHE/(row["key"]+"_tiles.npz")
        # Never use an existing reduction for survey decisions.
        x = power(row, manifest)
        np.savez(dest, x=x)
        arrays.append(x)
    return np.stack(arrays)


def forecast():
    rows = schedule()
    models, table = {}, []
    CACHE.mkdir(exist_ok=True)
    for i in range(0, len(rows), 6):
        x = reduction(rows[i:i+2])
        for tile in range(32):
            model, score = discover(x[:, tile])
            k = f"{i//6}_{tile}"
            models[k] = model
            table.append(item(i//6, tile, rows[i]["star"], 0, score))
    print("Discovery", Counter((r["usable"], r["joint"]) for r in table))
    save(HERE/"forecast.csv", table)
    (HERE/"models.json").write_text(json.dumps(models, separators=(",", ":"), allow_nan=False)+"\n")
    lock = HERE/"lock.json"
    if lock.exists():
        locked()
    else:
        lock.write_text(json.dumps(hashes(), indent=2)+"\n")


def validate():
    locked()
    rows = schedule()
    manifest = {r["key"]: r["sha256"] for r in read(HERE/"manifest.csv")}
    models = json.loads((HERE/"models.json").read_text())
    first = read(HERE/"forecast.csv")
    evaluations, table, hashes_out = [], [], []
    for i in range(0, len(rows), 6):
        x = reduction(rows[i+2:i+6], manifest)
        for r in rows[i:i+6]:
            path = CACHE/(r["key"]+"_tiles.npz")
            a = np.load(path)["x"]
            import hashlib
            hashes_out.append(dict(key=r["key"], sha256=hashlib.sha256(a.tobytes()).hexdigest()))
        for tile in range(32):
            key = f"{i//6}_{tile}"
            model = models[key]
            a = first[i//6*32+tile]
            scores = [{k: int(a[k]) for k in ("clock", "law", "code", "joint")} if model else None]
            for j in (0, 2):
                score = later(x[j:j+2, tile], model) if model else None
                scores.append(score)
                evaluations.append(item(i//6, tile, rows[i]["star"], j+2, score))
            table.append(dict(group=i//6, tile=tile, star=rows[i]["star"], **combine(scores)))
    save(HERE/"visits.csv", evaluations)
    save(HERE/"validation.csv", table)
    save(HERE/"reductions.csv", hashes_out)
    print("All visits", {k: sum(r[k] for r in table) for k in ("usable", "clock", "law", "code", "joint")})


if __name__ == "__main__":
    if sys.argv[1:] == ["forecast"]:
        forecast()
    elif sys.argv[1:] == ["validate"]:
        validate()
    else:
        raise SystemExit("Use search.py forecast or search.py validate")
