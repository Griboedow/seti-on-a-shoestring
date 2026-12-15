"""Use disjoint times to test a specific predicted pair at GJ 180."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np

import collect
from archive import HERE, CACHE, read, save
from inject import signal
from pairs import envelopes, normalize, scores, scan_scores

EXTRA = tuple(20 + 24*j for j in range(16))
FOLDER = CACHE / "gj180"
assert not set(EXTRA).intersection(collect.WINDOWS)


def acquire(item):
    row, group = item
    windows = EXTRA[group*4:group*4+4]
    collect.CACHE = FOLDER
    collect.WINDOWS = windows
    rec = collect.retry(dict(row, key=row["key"] + "_" + str(group)))
    return dict(**rec, windows=" ".join(map(str, windows)))


def evaluate(record, scan, group):
    raw = np.load(FOLDER / (record["key"] + ".npy"), allow_pickle=False)
    x = envelopes(raw)["quantized"][0][:, 11]
    ref = signal(4, 32, [7827, scan, group], "tent")
    values = {}
    for level in (0., .5, 1.):
        trial = normalize(x + level * ref) if level else x
        values[level] = scan_scores(scores(trial))[2]
    return values


def main():
    rows = [r for r in read(HERE / "extension/archive.csv") if r["key"].startswith("HIP22762_")]
    assert [r["key"] for r in rows] == [f"HIP22762_{j}" for j in range(6)]
    FOLDER.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(4) as pool:
        records = list(pool.map(acquire, [(r, g) for r in rows for g in range(4)]))
    path = HERE / "gj180_manifest.csv"
    if path.exists():
        assert [(r["key"], r["sha256"], r["windows"]) for r in read(path)] == [
            (r["key"], r["sha256"], r["windows"]) for r in records]
    save(path, records)
    out = []
    for scan in (0, 2, 4):
        for g in range(4):
            on = evaluate(records[scan*4+g], scan, g)
            off = evaluate(records[(scan+1)*4+g], scan+1, g)[0.]
            for level, value in on.items():
                out.append(dict(scan=scan, group=g, injected_rms=level, target=value, control=off,
                                usable=int(np.isfinite(value+off)), positive=int(value>0),
                                higher=int(value>off), both=int(value>0 and value>off)))
    save(HERE / "gj180.csv", out)
    for level in (0., .5, 1.):
        sample = [r for r in out if r["injected_rms"] == level]
        counts = [sum(r["both"] for r in sample if r["scan"] == j) for j in (0, 2, 4)]
        print(level, counts, {k: sum(r[k] for r in sample)
                              for k in ("usable", "positive", "higher", "both")})


if __name__ == "__main__":
    main()
