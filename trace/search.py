"""Freeze remote-band locations with visits 1–2 and then test visit 3."""

import argparse
import hashlib

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

from matched import EDGE, FAMILIES, STRIDE, coefficient, frequency, project
from predict import NATIVE, ROOT, SCR, STEP
from retrieve import BLOCKS, FORECAST, LOCATIONS, LOCK, digest, raw, verify_freeze

OUT = SCR / "spectra"
RANDOM = 9_999
SEED = 1340226
MAX_PEAKS = 50


def load(key, visit):
    with np.load(OUT / f"{key}_{visit}.npz") as data:
        return dict(data)


def preprocess(block, visit):
    """Fail closed if any decompressed sample differs from the table."""
    phase = "train" if visit < 3 else "validate"
    tab = pd.read_csv(ROOT / f"panels_{phase}.csv")
    selected = tab[(tab.block == block) & (tab.visit == visit)]
    expected = selected.data_sha256.item()
    path = OUT / f"checked_{block}_{visit}.txt"
    version = (
        digest(ROOT / "matched.py")
        + " "
        + digest(ROOT / "predictions.csv")
        + " "
        + expected
    )
    if path.exists() and path.read_text() == version:
        return
    f, p, h = raw(block, visit, False)
    assert h["downloaded_bytes"] == 0
    assert abs(f[0] - frequency(block, 0)) < 1e-5
    assert hashlib.sha256(p.astype("<f4", copy=False).tobytes()).hexdigest() == expected
    project(p, block, visit, FORECAST, OUT)
    path.write_text(version)


def train_block(block):
    rows = []
    for family in FAMILIES:
        key = f"{block}_{family}"
        a, b = [load(key, v) for v in (1, 2)]
        ix = np.arange(0, NATIVE, STRIDE)
        ix = ix[(ix >= EDGE) & (ix < NATIVE - EDGE)]
        values = np.minimum(a["z"][ix], b["z"][ix])
        peaks = find_peaks(values, distance=np.ceil(250 / (STRIDE * STEP)))[0]
        peaks = peaks[np.argsort(-values[peaks], kind="stable")[:MAX_PEAKS]]
        assert len(peaks) == MAX_PEAKS
        for rank, i in enumerate(ix[peaks]):
            rows.append(
                {
                    "block": block,
                    "model": family,
                    "rank": rank + 1,
                    "index": i,
                    "mid1_hz": frequency(block, i),
                    "factor": coefficient(block, family),
                    "z1": a["z"][i],
                    "z2": b["z"][i],
                    "positive1": a["pos"][i],
                    "positive2": b["pos"][i],
                }
            )
    return rows


def train():
    rows = []
    for block in BLOCKS:
        for visit in (1, 2):
            preprocess(block, visit)
        rows.extend(train_block(block))
        print("Training block complete", block, flush=True)
    loc = pd.DataFrame(rows)
    assert len(loc) == len(BLOCKS) * len(FAMILIES) * MAX_PEAKS
    trial = SCR / "training.csv"
    loc.to_csv(trial, index=False, float_format="%.9f")
    if LOCK.is_file():
        verify_freeze()
        # Platform-dependent FFT roundoff may affect the final significant figure.
        old = pd.read_csv(LOCATIONS)
        new = pd.read_csv(trial)
        pd.testing.assert_frame_equal(
            old, new, check_exact=False, atol=1.0e-4, rtol=1.0e-8
        )
    else:
        LOCATIONS.write_bytes(trial.read_bytes())
        LOCK.write_text(f"{digest(LOCATIONS)}  training.csv\n")
    print(LOCK.read_text(), flush=True)


def fixed():
    out = []
    families = FORECAST[FORECAST.visit == 1]
    controls = []
    for row in families.itertuples():
        v = [load(row.name, j) for j in (1, 2, 3)]
        n = len(v[0]["z"]) // 2
        test = np.array([x["z"][n] for x in v])
        positives = np.array([x["pos"].item() for x in v])
        floor = np.min([x["z"] for x in v], axis=0)
        m = np.isfinite(floor)
        rank = int(np.sum(floor[m] >= floor[n]))
        p = rank / m.sum()
        adj = min(1.0, p * 41)
        known = row.kind == "known"
        passed = (
            not known and adj <= 0.025 and np.all(test >= 3) and np.all(positives >= 10)
        )
        out.append(
            {
                "name": row.name,
                "kind": row.kind,
                "block": row.block,
                "mid1_hz": row.mid_hz,
                "z1": test[0],
                "z2": test[1],
                "z3": test[2],
                "positive1": positives[0],
                "positive2": positives[1],
                "positive3": positives[2],
                "minimum": min(test),
                "rank": rank,
                "translations": m.sum(),
                "p_rank": p,
                "p_adjusted": np.nan if known else adj,
                "passed": passed,
            }
        )
        controls.append(
            {
                "name": row.name,
                "kind": row.kind,
                "crit": np.quantile(floor[m], 1 - 0.025 / 41, method="higher"),
                "q99": np.quantile(floor[m], 0.99),
                "q999": np.quantile(floor[m], 0.999),
                "maximum": np.max(floor[m]),
            }
        )
    df = pd.DataFrame(out)
    df.to_csv(ROOT / "fixed.csv", index=False, float_format="%.9f")
    pd.DataFrame(controls).to_csv(
        ROOT / "fixed_controls.csv", index=False, float_format="%.9f"
    )
    print(
        df.query("kind!='known'").nlargest(5, "minimum").round(3).to_string(index=False)
    )
    print(df.query("kind=='known'").round(3).to_string(index=False))


def validate():
    verify_freeze()
    loc = pd.read_csv(LOCATIONS)
    n = NATIVE - 2 * EDGE
    rng = np.random.default_rng(SEED)
    null = np.full(RANDOM, -np.inf)
    results = []
    for block in BLOCKS:
        preprocess(block, 3)
        delta = rng.integers(1, n, size=(RANDOM, 1))
        for family in FAMILIES:
            sub = loc[(loc.block == block) & (loc.model == family)].copy()
            k = sub["index"].to_numpy()
            train_min = np.minimum(sub.z1.to_numpy(), sub.z2.to_numpy())
            arm = load(f"{block}_{family}", 3)
            z = arm["z"]
            sub["z3"] = z[k]
            sub["positive3"] = arm["pos"][k]
            sub["minimum"] = np.minimum(train_min, z[k])
            shifted = z[(k[None, :] - EDGE + delta) % n + EDGE]
            maxima = np.max(np.minimum(train_min[None, :], shifted), axis=1)
            null = np.maximum(null, maxima)
            results.append(sub)
        print("Withheld block complete", block, flush=True)
    full = pd.concat(results, ignore_index=True).sort_values("minimum", ascending=False)
    assert np.isfinite(null).all()
    full["p_family"] = (
        RANDOM
        + 1
        - np.searchsorted(np.sort(null), full.minimum.to_numpy(), side="left")
    ) / (RANDOM + 1)
    full["passed"] = (
        (full.p_family <= 0.025)
        & (full.minimum >= 3)
        & (full[["positive1", "positive2", "positive3"]].min(axis=1) >= 10)
    )
    keep = [
        "block",
        "model",
        "rank",
        "z3",
        "positive3",
        "minimum",
        "p_family",
        "passed",
    ]
    full[keep].to_csv(ROOT / "validation.csv", index=False, float_format="%.9f")
    pd.DataFrame({"maximum": null}).to_csv(
        ROOT / "null_maxima.csv", index=False, float_format="%.9f"
    )
    print(full.head(5).round(4).to_string(index=False))
    print("Control maxima", np.quantile(null, [0, 0.5, 0.95, 0.975, 1]))
    fixed()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["train", "validate"])
    if parser.parse_args().stage == "train":
        train()
    else:
        validate()
