"""Learn one context table per tile on the first scan, then evaluate locked forecasts."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import sys
import numpy as np

from acquire import HERE, CACHE, inputs
from grammar import discover, later, decide, diagnostics, final

FILES = ("protocol.md", "selection.md", "grammar.py", "acquire.py", "search.py", "simulate.py",
         "../joint_radio/inputs.py", "../collect.py", "../pairs.py", "../archive.csv",
         "../extension/archive.csv", "../manifest.csv", "../extension/manifest.csv",
         "forecast.csv", "models.json")
FIELDS = ("first", "rate", "bits", "terms", "control", "margin")


def hashes():
    return {f: inputs.digest(HERE/f) for f in FILES}


def locked():
    if hashes() != json.loads((HERE/"lock.json").read_text()):
        raise ValueError("Check frozen method and models")


def payload(x):
    return hashlib.sha256(x.tobytes()).hexdigest()


def reduce(files, data=None):
    rows, values = [], []
    for r in files:
        x = inputs.power(r, data)
        np.savez(CACHE/(r["key"]+"_tiles.npz"), x=x)
        rows.append(dict(key=r["key"], digest=payload(x)))
        values.append(x)
    return rows, np.stack(values)


def cached(files, digests):
    values = []
    for r in files:
        x = np.load(CACHE/(r["key"]+"_tiles.npz"), allow_pickle=False)["x"]
        if payload(x) != digests[r["key"]]:
            raise ValueError("Invalid reduced scan")
        values.append(x)
    return np.stack(values)


def prefixed(tag, score):
    return {tag+"_"+k: score[k] if score else "" for k in FIELDS}


def train_group(files):
    records, x = reduce(files[:2])
    models, results = [], []
    for tile in range(32):
        fit, score = discover(x[:, tile])
        models.append(fit)
        results.append(dict(group=files[0]["group"], star=files[0]["star"], tile=tile,
                            **{k:fit[k] if fit else "" for k in ("width", "alphabet", "depth")},
                            **prefixed("a", score)))
    return records, results, models


def fit_groups():
    CACHE.mkdir(exist_ok=True)
    schedule = inputs.schedule()
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(train_group, [schedule[i:i+6] for i in range(0, 168, 6)]))
    flat = lambda i: [row for result in out for row in result[i]]
    inputs.save(HERE/"training.csv", flat(0))
    inputs.save(HERE/"forecast.csv", flat(1))
    (HERE/"models.json").write_text(json.dumps(flat(2), separators=(",", ":"))+"\n")
    file = HERE/"lock.json"
    if file.exists():
        locked()
    else:
        file.write_text(json.dumps(hashes(), indent=2)+"\n")
    print("Fits", sum(m is not None for m in flat(2)), flush=True)


def evaluate_group(task):
    files, models, first, manifest = task
    log, later_scans = reduce(files[2:], manifest)
    results = []
    for tile, (fit, r) in enumerate(zip(models, first, strict=True)):
        a = {k:float(r["a_"+k]) for k in FIELDS} if fit else None
        b, c = [later(later_scans[i:i+2, tile], fit) for i in (0, 2)]
        results.append(dict(**r, **prefixed("b", b), **prefixed("c", c), **decide([a, b, c])))
    return log, results


def validate():
    locked()
    schedule = inputs.schedule()
    models = json.loads((HERE/"models.json").read_text())
    first = inputs.read(HERE/"forecast.csv")
    manifest = {r["key"]: r["sha256"] for r in inputs.read(HERE/"manifest.csv")}
    jobs = [(schedule[g*6:g*6+6], models[g*32:g*32+32], first[g*32:g*32+32], manifest)
            for g in range(28)]
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(evaluate_group, jobs))
    log = [r for result in out for r in result[0]]
    inputs.save(HERE/"later.csv", log)
    data = [r for result in out for r in result[1]]
    best = max([r for r in data if r["usable"]], key=lambda r:r["weakest"])
    d = {r["key"]: r["digest"] for r in log}
    for i, row in enumerate(data):
        run = row["preliminary"] or row is best
        if run:
            start = 6*(i//32)
            x = cached(schedule[start+2:start+6], d)[:, i%32]
        for j, tag in enumerate(("b", "c")):
            check = diagnostics(x[2*j], models[i], [81494, i, j]) if run else {}
            for k in ("pairs_ge", "pairs_max", "spectrum_ge", "spectrum_max"):
                row[tag+"_"+k] = check.get(k, "")
        row["retained"] = final(row)
    inputs.save(HERE/"validation.csv", data)
    print({k:sum(r[k] for r in data) for k in ("usable", "preliminary", "retained")})
    print("Largest minimum margin", best)


if __name__ == "__main__":
    {"forecast": fit_groups, "validate": validate}[sys.argv[1]]()
