"""Select return laws on the first scan. Keep all usable and incomplete trials."""
from concurrent.futures import ProcessPoolExecutor
import json
import sys
import numpy as np
from acquire import HERE, CACHE, inputs
from receiver import trains, valid, prepare, gate, check

FILES = ("selection.md", "protocol.md", "branch_plan.md", "acquire.py", "search.py", "receiver.py", "inject.py",
         "forecast.csv", "models.json", "manifest.csv", "../joint_radio/inputs.py",
         "../archive.csv", "../extension/archive.csv", "../manifest.csv", "../extension/manifest.csv")


def hashes():
    return {f:inputs.digest(HERE/f) for f in FILES}


def locked():
    if hashes() != json.loads((HERE/"lock.json").read_text()):
        raise ValueError("Check discovery and model hashes")


def raw(files, lookup=None):
    arrays = []
    for r in files:
        if r["scan"] >= 2 and lookup is None:
            raise ValueError("Cannot load validation during discovery")
        dest = inputs.path(r)
        expected = r["original"] if r["scan"] < 2 else lookup[r["key"]]
        if r["scan"] < 2 and (not dest.exists() or inputs.digest(dest) != expected):
            dest = CACHE/"old"/(r["key"]+".npy")
        if inputs.digest(dest) != expected:
            raise ValueError("Incorrect scan digest")
        arrays.append(np.load(dest, mmap_mode="r", allow_pickle=False))
    return arrays


def index(r):
    return {k:v for k,v in r.items() if k.startswith(("train_", "a_", "off_a_"))}


def group(job):
    files, models, lookup = job
    g, star = files[0]["group"], files[0]["star"]
    data = raw(files[:2] if models is None else files, lookup)
    # Copy only one tile per iteration and preserve all stored code values.
    fit, records = [], []
    for tile in range(32):
        row = [trains(x[:,:,16*tile:16*(tile+1)]) for x in data]
        header = dict(group=g, star=star, tile=tile)
        if models is None:
            stats, model = gate([*row,[],[],[],[]], None)
            fit.append(model)
            records.append(dict(**header, **index(stats)))
        else:
            stats, model = check(row, models[tile], [43812,g,tile])
            if model != models[tile]:
                raise ValueError("Training split changed")
            counts = {f"windows{i}": len(valid(x)) for i,x in enumerate(row)}
            counts.update({f"peaks{i}":sum(len(r.t) for r in valid(x)) for i,x in enumerate(row)})
            records.append(dict(**header, **counts, **stats))
    return records,fit


def run(stage):
    seq = inputs.schedule()
    if stage == "forecast":
        jobs = [(seq[i:i+6], None, None) for i in range(0,len(seq),6)]
    elif stage == "validate":
        locked()
        models = json.loads((HERE/"models.json").read_text())
        lookup = {r["key"]:r["sha256"] for r in inputs.read(HERE/"manifest.csv")}
        jobs = [(seq[6*g:6*g+6],models[32*g:32*g+32],lookup) for g in range(28)]
    else:
        raise ValueError(stage)
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(group,jobs))
    results = [r for t,_ in out for r in t]
    if stage == "forecast":
        fits = [m for _,q in out for m in q]
        inputs.save(HERE/"forecast.csv",results)
        (HERE/"models.json").write_text(json.dumps(fits,separators=(",",":"),allow_nan=False)+"\n")
        path = HERE/"lock.json"
        if path.exists():
            locked()
        else:
            path.write_text(json.dumps(hashes(),indent=2)+"\n")
        print("Fitted", sum(m is not None for m in fits))
    else:
        inputs.save(HERE/"validation.csv", results)
        for k in ("covered","feasible","preliminary","passed"):
            print(k,sum(r[k] for r in results))
    for k in ("train", "a", "off_a"):
        print(k,sum(r[k+"_usable"] for r in results),sum(r[k+"_passed"] or 0 for r in results))


if __name__ == "__main__":
    run(sys.argv[1])
