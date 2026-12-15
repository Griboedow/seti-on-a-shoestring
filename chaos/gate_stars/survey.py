"""Transfer the frozen sample gate to two TESS panels, with a disjoint confirmation."""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import argparse
import hashlib
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"sample_gate"))
import gate
sys.path.pop(0)
import numpy as np
import pandas as pd

PANELS = {"active": "return_visits", "hosts": "grammar_visits"}
FLUXES = ("pdc", "sap")
METHODS = {"local": gate.K, "gaussian": gate.REG, "zero": [0]}
PARTS = ("cal", "B", "C")
SIZES = (4096, 4096, 8192, 8192)


def pin(create=False):
    gate.lock()
    files = ["protocol.md", "survey.py", "../sample_gate/plan.json", "../state_slots/slots.py"]
    files += [f"../{folder}/{name}.csv" for folder in PANELS.values()
              for name in ("selection", "A", "B", "C")]
    hashes = {name: hashlib.sha256((HERE/name).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
              for name in files}
    path = HERE/"plan.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(hashes, indent=2, sort_keys=True)+"\n").encode())
    assert hashes == json.loads(path.read_text())


@lru_cache(maxsize=1)
def manifests():
    result = {}
    for group, folder in PANELS.items():
        directory = HERE.parent/folder
        selected = pd.read_csv(directory/"selection.csv")
        for stage in "ABC":
            src = pd.read_csv(directory/(stage+".csv"))
            assert sorted(zip(src.TICID, src.sector)) == sorted(zip(
                selected[selected.stage == stage].TICID, selected[selected.stage == stage].sector))
            for r in src.to_dict("records"):
                key = r["TICID"]
                visits = result.setdefault(key, {})
                assert stage not in visits
                visits[stage] = dict(group=group, **r)
    assert len(result) == 320
    for visits in result.values():
        assert len({v["group"] for v in visits.values()}) == 1
        assert visits["A"]["sector"] < visits["B"]["sector"] < visits["C"]["sector"]
    return result


def load(row, start=0):
    """Same mask as state_slots.flux, retaining the native unlogged fluxes."""
    data = np.full((2, 8192), np.nan)
    if row["status"] != "ok" or not row["crowd"] >= 0.8:
        return data
    path = HERE.parent/PANELS[row["group"]]/"scratch"/f"lc_{row['TICID']}_{row['sector']}.npz"
    with np.load(path, allow_pickle=False) as f:
        assert str(f["sha256"]) == row["sha256"] and int(f["TICID"]) == row["TICID"]
        assert int(f["sector"]) == row["sector"]
        cad, time, flags, p, a, sky = [f[k] for k in ("cad", "time", "flag", "pdc", "sap", "background")]
    cad = cad-cad[0]
    assert len(cad) == row["n"] and (np.diff(cad) > 0).all() and cad[-1] >= start+8191
    ok = (flags == 0) & (p > 0) & (a > 0) & np.isfinite(np.stack([time, p, a, sky])).all(axis=0)
    keep = ok & (cad >= start) & (cad < start+8192)
    data[:, cad[keep]-start] = np.stack([p[keep], a[keep]])
    return data


def sections(tic, later=False):
    a, b, c = [load(row, 8192 if later and stage != "A" else 0)
               for stage, row in manifests()[tic].items()]
    return [a[:, :4096], a[:, 4096:], b, c]


def messages(tic, later=False):
    rng = np.random.default_rng(189100+int(tic))
    out = [rng.integers(2, size=n//2) for n in SIZES[1:]]
    if later:
        out[1:] = [rng.integers(2, size=4096) for _ in range(2)]
    return out


def shuffle(x, tic):
    rng = np.random.default_rng(902000+int(tic))
    sections = []
    for data in x:
        ok = np.flatnonzero(np.isfinite(data[0]))
        new = data.copy()
        new[:, ok] = data[:, rng.permutation(ok)]
        sections.append(new)
    return sections


def audit(tic, arrays, test="primary"):
    info = manifests()[tic]
    record = dict(TICID=tic, group=info["A"]["group"], test=test)
    for stage, visit in info.items():
        record[stage+"_sector"] = visit["sector"]
        record[stage+"_clean"] = int(visit["status"] == "ok" and visit["crowd"] >= 0.8)
    assert [a.shape for a in arrays] == [(2, n) for n in SIZES]
    for x, name in zip(arrays, ("train", *PARTS), strict=True):
        finite = np.isfinite(x)
        assert np.array_equal(finite[0], finite[1]) and (x[finite] > 0).all()
        if name == "train":
            record["starts"] = int(gate.WINDOW(finite[0], 10).all(axis=1).sum())
        else:
            frames = finite[0].reshape(-1, 2).all(axis=1)
            record[name+"_frames"] = int(frames.sum())
            valid = gate.WINDOW(frames, 5).all(axis=1)
            record[name+"_centers"] = int(valid.sum())
    record["covered"] = int(record["starts"] >= 256 and
                            min(record[f"{s}_centers"] for s in PARTS) >= 200)
    if not record["covered"]:
        return record
    bits = messages(tic, test == "later")
    for i, reduction in enumerate(FLUXES):
        result, meta, _ = gate.evaluate([x[i] for x in arrays], bits, 1.0, tic)
        assert meta["training"] == record["starts"]
        assert [meta[k] for k in ("calibration", "b", "c")] == [record[s+"_centers"] for s in PARTS]
        for method, options in METHODS.items():
            rows = [r for r in result if r["method"] == method]
            assert [r["parameter"] for r in rows] == options
            prefix = reduction + "_" + method
            if method != "zero":
                record[prefix+"_choice"] = next(i for i, r in enumerate(rows) if r["selected"])
            for k, row in enumerate(rows):
                for s in PARTS:
                    record[f"{prefix}{k}_{s}"] = round(2*record[s+"_centers"]*row[s])
    return record


def run_one(key):
    tic, mode = key
    arrays = sections(tic, mode == "later")
    if mode == "shuffled":
        arrays = shuffle(arrays, tic)
    return audit(tic, arrays, mode)


def score(r, reduction, method, part):
    idx = int(r[reduction+"_"+method+"_choice"]) if method != "zero" else 0
    return r[f"{reduction}_{method}{idx}_{part}"] / (2*r[part+"_centers"])


def summary(df):
    rows = []
    for rec in df[df.covered == 1].to_dict("records"):
        scores = {m: np.array([score(rec, red, m, part) for red in FLUXES for part in ("B", "C")])
                  for m in METHODS}
        rows.append(dict(TICID=rec["TICID"], group=rec["group"], test=rec["test"],
                         local=scores["local"].min(), gaussian=scores["gaussian"].min(),
                         margin=(scores["local"]-scores["gaussian"]).min()))
    return pd.DataFrame(rows)


def chosen(df):
    scores = summary(df)
    best = scores.sort_values(["local", "TICID"], ascending=[False, True]).drop_duplicates("group")
    extra = scores[(scores.local >= 0.75) | (scores.gaussian >= 0.75)]
    return best.TICID.tolist(), sorted(set(best.TICID) | set(extra.TICID))


def store(df, name, create):
    path = HERE/(name+".csv")
    if create and not path.exists():
        df.to_csv(path, index=False, lineterminator="\n", float_format="%.0f")
    pd.testing.assert_frame_equal(df, pd.read_csv(path), check_dtype=False, check_exact=True)


def packet(tic, create):
    data = np.concatenate(sections(tic), axis=1)
    small = data.astype("f4")
    np.testing.assert_array_equal(small, data)
    path = HERE/f"tic_{tic}.npz"
    if create and not path.exists():
        np.savez_compressed(path, flux=small)
    with np.load(path, allow_pickle=False) as loaded:
        np.testing.assert_array_equal(loaded["flux"], data)


def run(create=False):
    pin(create)
    panel = manifests()
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = []
        for i, result in enumerate(pool.map(run_one, [(tic, "primary") for tic in sorted(panel)]), 1):
            rows.append(result)
            if i % 40 == 0:
                print(i, "of", len(panel), flush=True)
        df = pd.DataFrame(rows)
        store(df, "decisions", create)
        best, targets = chosen(df)
        jobs = [(tic, mode) for tic in targets for mode in ("later", "shuffled")]
        checks = pd.DataFrame(pool.map(run_one, jobs))
        store(checks, "checks", create)
    for tic in best:
        packet(tic, create)
    print(summary(df).groupby("group")[["local", "gaussian", "margin"]].agg(["size", "median", "max"]))
    print(summary(df).query("TICID in @targets").to_string(index=False))
    print(summary(checks).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true", help="Write missing snapshots before checking them")
    run(parser.parse_args().create)
