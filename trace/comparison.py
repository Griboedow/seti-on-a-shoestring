"""Broader controls for previously reported, nonblind comparison-scan scores."""

import argparse
import hashlib
import shutil
import time

import numpy as np
import pandas as pd
from scipy.fft import rfft
from scipy.special import ndtri
from scipy.stats import rankdata

from local import FIRST, WIDTH, interpolate, spectra
from matched import convolve, frequency
from predict import CAD, DT, NATIVE, ROOT, STEP, TOP
from retrieve import CACHE, remote_h5, reserved

B = 248
RECORDS = (
    pd.read_csv(ROOT.parent / "offcheck" / "archive_index.csv")
    .query("candidate=='mlc1' and scan in (1,3)")
    .sort_values("scan")
    .to_dict("records")
)
ZERO = round((FIRST - frequency(B, 0)) / STEP)
MARK = ZERO + 2047
PREFIX = {1: "first", 3: "second"}


def local_cache(rec):
    key = hashlib.sha256((rec["url"] + " " + str(rec["md5"])).encode()).hexdigest()[:20]
    old = ROOT.parent / "offcheck" / "scratch" / "ranges" / key
    here = CACHE / key
    here.mkdir(exist_ok=True, parents=True)
    for path in old.glob("*.dat"):
        new = here / path.name
        if not new.exists():
            shutil.copyfile(path, new)


def panels(download=False):
    original = spectra()
    records = []
    raw = {}
    for rec in RECORDS:
        scan = int(rec["scan"])
        if download:
            local_cache(rec)
        center_mhz = (TOP - (B * NATIVE + NATIVE // 2 - 1) * STEP) * 1e-6
        f, p, h = remote_h5.cutout(
            rec,
            center_mhz,
            channels=NATIVE,
            rows=range(16),
            cache=CACHE,
            limit=60_000_000 if download else 0,
        )
        assert h["source_name"] == rec["source"]
        assert abs(h["tstart"] - CAD.tstart.iloc[scan]) < 1e-8
        assert h["first_native_index"] == (B + 1) * NATIVE - 1
        assert abs(f[ZERO] * 1e6 - FIRST) < 1e-5
        cut = p[:, ZERO : ZERO + 4096]
        assert np.array_equal(cut, original[scan])
        raw[scan] = p
        records.append(
            {
                "scan": scan,
                "source": rec["source"],
                "first_hz": f[0] * 1e6,
                "last_hz": f[-1] * 1e6,
                "integrations": len(p),
                "channels": len(f),
                "matched_pixels": cut.size,
                "data_sha256": hashlib.sha256(
                    p.astype("<f4", copy=False).tobytes()
                ).hexdigest(),
                "cutout_sha256": hashlib.sha256(
                    cut.astype("<f4", copy=False).tobytes()
                ).hexdigest(),
                "archive_md5": rec["md5"],
            }
        )
        print("OFF", scan, h["downloaded_bytes"], reserved(), flush=True)
        if h["downloaded_bytes"]:
            time.sleep(2)
    if download:
        pd.DataFrame(records).to_csv(ROOT / "panels_off.csv", index=False)
    else:
        expected = pd.read_csv(ROOT / "panels_off.csv")
        assert expected.data_sha256.tolist() == [r["data_sha256"] for r in records]
    return raw


def path(scan, model, reverse):
    center, speed = interpolate(scan, model)
    offsets = (center - frequency(B, MARK)) / STEP
    width = np.hypot(WIDTH, speed * DT / np.sqrt(12)) / STEP
    if reverse:
        return offsets[::-1], width[::-1]
    return offsets, width


def rankrows(fft, offsets, width, sep):
    v = convolve(fft, offsets, width, sep)
    for i, line in enumerate(v):
        # Exclude wrapped Gaussian tails at either boundary.
        radius = (sep + 4) * width[i] + 2
        n0 = max(0, int(np.ceil(radius - offsets[i])))
        n1 = min(NATIVE, NATIVE - int(np.ceil(radius + offsets[i])))
        line[:n0] = np.nan
        line[n1:] = np.nan
        r = rankdata(line[n0:n1])
        line[n0:n1] = ndtri((r - 0.5) / (n1 - n0))
    return v.astype("f4")


def rank_stats(z):
    selected = np.isfinite(z)
    n = selected.sum()
    rank = np.sum(z >= z[MARK])
    return {"score": z[MARK], "rank": rank, "count": n, "p_rank": rank / n}


def by_region(scores, key):
    dist = abs(np.arange(NATIVE) - MARK) * STEP
    ranges = [
        ("inner", 0.0, 2048 * STEP),
        ("near", 2048 * STEP, 100000.0),
        ("middle", 100000.0, 500000.0),
        ("outer", 500000.0, np.inf),
    ]
    rows = []
    for name, left, right in ranges:
        use = np.isfinite(scores) & (dist >= left) & (dist < right)
        more = np.sum(scores[use] >= scores[MARK])
        extra = int(not use[MARK])
        rows.append(
            dict(
                **key,
                region=name,
                score=scores[MARK],
                n=use.sum(),
                at_least_as_high=more,
                tail=(more + extra) / (use.sum() + extra),
            )
        )
    return rows


def leave_blocks(x, key):
    rows = []
    options = [
        ("first_early", np.arange(8)),
        ("first_late", np.arange(8, 16)),
        ("second_early", np.arange(16, 24)),
        ("second_late", np.arange(24, 32)),
    ]
    keep = np.arange(32)
    for j in range(8):
        options.append((f"omit{j + 1}", keep[keep // 4 != j]))
    for name, ids in options:
        z = x[ids].sum(axis=0, dtype="f8") / np.sqrt(len(ids))
        rows.append(dict(**key, part=name, **rank_stats(z)))
    return rows


def diagnostic_profiles(blocks):
    # Rebin the measured powers onto relative frequency. Remove one constant per row
    # using the ±0.8–1.2 kHz wings, then tabulate all row and stack averages.
    data = []
    for model in ["chord", "quadratic", "hermite"]:
        for scan, raw in blocks.items():
            pos, _width = path(scan, model, False)
            freq = np.arange(-420, 421) * STEP
            indices = MARK + np.floor(pos[:, None]).astype(int) + np.arange(-420, 421)
            alpha = (pos - np.floor(pos))[:, None]
            p = (1 - alpha) * np.take_along_axis(
                raw, indices, axis=1
            ) + alpha * np.take_along_axis(raw, indices + 1, axis=1)
            ref = p[:, abs(freq) >= 800].mean(axis=1, keepdims=True)
            out = p / ref - 1
            for j, df in enumerate(freq):
                data.append(
                    {
                        "model": model,
                        "scan": scan,
                        "offset_hz": df,
                        "mean": out[:, j].mean(),
                        "median": np.median(out[:, j]),
                        "early": out[:8, j].mean(),
                        "late": out[8:, j].mean(),
                    }
                )
    pd.DataFrame(data).to_csv(
        ROOT / "off_spectra.csv", index=False, float_format="%.8f"
    )


def run():
    data = panels(False)
    diagnostic_profiles(data)
    tables = []
    zones = []
    parts = []
    grids = []
    # Diagnostic trial burden. Keep the unoptimized pooled chord as the threshold.
    choices = {
        k: np.full(NATIVE, -np.inf) for k in ("three_paths", "pooled", "each_or_pooled")
    }
    counts = dict.fromkeys(choices, 0)
    threshold = None
    # Float64 input keeps numerical differences from narrow DC spikes small.
    for sep in (6, 0, 4, 8, 12):
        bank = {}
        for scan, raw in data.items():
            a = raw.astype("f8")
            if sep == 0:
                shaped = a.reshape(-1, 4096)
                shaped /= np.median(shaped, axis=1, keepdims=True)
            else:
                a /= np.median(a, axis=1, keepdims=True)
            bank[scan] = rfft(a - 1, axis=1)
        for model in ["chord", "quadratic", "hermite"]:
            for reverse in [False, True] if sep == 6 else [False]:
                key = {"model": model, "reference_sigma": sep, "reversed": reverse}
                rows = np.empty((32, NATIVE), dtype="f4")
                for i, scan in enumerate((1, 3)):
                    off, w = path(scan, model, reverse)
                    rows[16 * i : 16 * (i + 1)] = rankrows(bank[scan], off, w, sep)
                if sep == 6 and not reverse:
                    parts.extend(leave_blocks(rows, key))
                for name, group in [
                    ("first", rows[:16]),
                    ("second", rows[16:]),
                    ("pooled", rows),
                ]:
                    z = group.sum(axis=0, dtype="f8") / np.sqrt(len(group))
                    stat = rank_stats(z)
                    if (
                        sep == 6
                        and not reverse
                        and model == "chord"
                        and name == "pooled"
                    ):
                        threshold = z[MARK]
                    if not reverse:
                        for label, values in choices.items():
                            if label != "each_or_pooled" and name != "pooled":
                                continue
                            if label == "three_paths" and sep != 6:
                                continue
                            np.maximum(values, z, out=values)
                            counts[label] += 1
                    tables.append(
                        dict(
                            **key,
                            test=name,
                            **stat,
                            pooled_adjusted=min(1.0, stat["p_rank"] * 3)
                            if name == "pooled" and sep == 6 and not reverse
                            else np.nan,
                        )
                    )
                    zones.extend(by_region(z, dict(**key, test=name)))
                    if sep in (0, 6):
                        for ix in range(-212, 213):
                            grids.append(
                                dict(
                                    **key,
                                    test=name,
                                    offset_hz=ix * STEP,
                                    score=z[MARK + ix],
                                )
                            )
                        if sep == 6 and name == "pooled":
                            print(key, stat, flush=True)
    trial_burden = []
    for label, vals in choices.items():
        valid = np.isfinite(vals)
        total = valid.sum()
        count = np.sum(vals[valid] >= threshold)
        trial_burden.append(
            {
                "options": label,
                "models": counts[label],
                "chord_threshold": threshold,
                "n_positions": total,
                "as_high": count,
                "tail": count / total,
            }
        )
    for label, records in [
        ("off_choices", trial_burden),
        ("off_wide", tables),
        ("off_regions", zones),
        ("off_parts", parts),
        ("off_profile", grids),
    ]:
        pd.DataFrame(records).to_csv(
            ROOT / f"{label}.csv", index=False, float_format="%.9f"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["fetch", "test"])
    if parser.parse_args().stage == "fetch":
        panels(True)
    else:
        run()
