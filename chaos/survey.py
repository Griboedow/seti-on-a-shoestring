"""Run discovery and validation separately. Verify fixed coordinates before replay."""
from collections import defaultdict
import hashlib
import json
import sys

import numpy as np

from archive import HERE, CACHE, read, save
from pairs import MODES, LAGS, choose, envelopes, scan_scores, scores, statistics, validate


def digest(path):
    content = path.read_bytes()
    if path.suffix != ".npy":
        content = content.replace(b"\r\n", b"\n")
    return hashlib.sha256(content).hexdigest()


def coordinates():
    rows = read(HERE / "archive.csv")
    stars = defaultdict(list)
    for start in range(0, len(rows), 6):
        group = rows[start:start+6]
        source = group[0]["source"]
        keys = [r["key"] for r in group]
        if (keys != [keys[0][:-1] + str(i) for i in range(6)] or
                any((r["source"] == source) != (j % 2 == 0) for j, r in enumerate(group))):
            raise ValueError(keys)
        stars[source].append(keys)
    return dict(stars)


def keys_for(groups, discovery):
    return [k for group in groups for k in (group[:2] if discovery else group[2:])]


def data(keys, matrices):
    return np.stack([matrices[k] for k in keys]).reshape(-1, 2, 32, 4)


def fixed_inputs():
    paths = ("protocol.md", "quantization.md", "archive.csv", "manifest.csv", "pairs.py",
             "survey.py", "collect.py", "archive.py", "forecasts.csv", "discovery.csv")
    return {p: digest(HERE / p) for p in paths}


def verify_lock():
    if json.loads((HERE / "lock.json").read_text()) != fixed_inputs():
        raise ValueError("Frozen inputs changed. Check the original discovery files.")


def cell_from(row):
    return (int(row["tile"]), LAGS.index(int(row["lag"]))) if row["tile"] else None


def run(discovery):
    if not discovery:
        verify_lock()
        predictions = {(r["mode"], r["star"]): cell_from(r) for r in read(HERE / "forecasts.csv")}
    scans = {r["key"]: r for r in read(HERE / "manifest.csv")}
    stars = coordinates()
    matrices = {mode: {} for mode in MODES}
    checks, summary, details = [], [], []
    for star, groups in stars.items():
        keys = keys_for(groups, discovery)
        for key in keys:
            path = CACHE / (key + ".npy")
            if digest(path) != scans[key]["sha256"]:
                raise ValueError("Mismatched file " + key)
            power = np.load(path, allow_pickle=False)
            for mode, (x, count) in envelopes(power).items():
                w = scores(x)
                mat = scan_scores(w)
                matrices[mode][key] = mat
                if mode == "quantized":
                    np.savez(CACHE / (key + "_reduced.npz"), x=x, mat=mat)
                checks.append(dict(key=key, mode=mode, valid_channels=int(count.sum()),
                                   valid_window_tiles=int(np.isfinite(x[..., 0]).sum()),
                                   valid_scan_tiles=int(np.isfinite(mat[:, 0]).sum()),
                                   negative_channels=int((power.min(axis=1) < 0).sum())))
        for mode in MODES:
            arr = data(keys, matrices[mode])
            row = dict(star=star, mode=mode)
            if discovery:
                cell = choose(arr)
                valid, diff, _, _ = statistics(arr)
                row.update(eligible=int(valid.sum()), tile="", lag="", center_mhz="",
                           half_ms="", discovery_difference="")
                if cell is not None:
                    i, j = cell
                    hdr = scans[keys[0]]
                    freq = float(hdr["fch1"]) + (1024 + i*16 + 7.5)*float(hdr["df"])
                    row.update(tile=i, lag=LAGS[j], center_mhz=freq,
                               half_ms=1000*LAGS[j]*float(hdr["dt"]),
                               discovery_difference=round(float(diff[cell]), 9))
            else:
                cell = predictions[mode, star]
                row.update(validate(arr, cell))
                if cell is not None:
                    for key in keys:
                        details.append(dict(star=star, mode=mode, key=key,
                                            score=matrices[mode][key][cell]))
            summary.append(row)
    if discovery:
        save(HERE / "discovery.csv", checks)
        save(HERE / "forecasts.csv", summary)
        lock = HERE / "lock.json"
        if lock.exists():
            verify_lock()
        else:
            lock.write_text(json.dumps(fixed_inputs(), indent=2) + "\n")
    else:
        save(HERE / "validation_coverage.csv", checks)
        save(HERE / "validation.csv", summary)
        save(HERE / "held_out_scores.csv", details)
    for row in summary:
        print(row)


if __name__ == "__main__":
    if sys.argv[1:] not in (["discover"], ["validate"]):
        raise SystemExit("Run survey.py discover, then survey.py validate")
    run(sys.argv[1] == "discover")
