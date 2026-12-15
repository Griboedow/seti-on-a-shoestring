"""Separate follow-up on untouched settings. See alignment_plan.md."""
import argparse
import json

import numpy as np
import pandas as pd
from scipy.signal import hilbert

import archive as ar
import features as ft

TARGET = list(range(44, 49))
DISTANT = [31, 61]
READERS = ("alignment", "cosines", "lock") + ft.CHANNELS


def align(signal):
    analytic = hilbert(signal, axis=1)[:, 64:-64]
    u = analytic / np.maximum(np.abs(analytic), 1e-14)
    return abs(u.mean(axis=2)).mean(axis=1)


def measure(x):
    z = ft.compute(x)
    data = x.reshape(-1, ft.N, 3)
    y = data - data.mean(axis=1, keepdims=True)
    spec = np.fft.rfft(y * np.hanning(ft.N)[None, :, None], axis=1)
    k = z["bin"][:, None, :]
    phi = np.angle(np.take_along_axis(spec, k, axis=1))
    tones = np.cos(2*np.pi*np.arange(ft.N)[None, :, None]*k/ft.N + phi)
    z["alignment"] = align(y)
    z["cosines"] = align(tones)
    return z


def sweep(exp, fetch, sources):
    rows = []
    for r in [70, 55]:
        ids = TARGET + DISTANT if exp == 3 and r == 70 else TARGET
        sources.update(ar.obtain(r, exp, ids, fetch))
        for i in ids:
            for branch, member in [("up", i), ("down", 203-i)]:
                x = ar.array(r, exp, member)
                for start in ([0] if exp == 2 else [0, 3]):
                    feat = measure(x[:, start:start+3])
                    for j in range(len(x) // ft.N):
                        row = dict(resistance=r, setting=i, branch=branch, member=member,
                                   triplet=start+1, block=j)
                        for name in READERS:
                            if name in ft.CHANNELS:
                                row.update({f"{name}_{c+1}": feat[name][j, c] for c in range(3)})
                            else:
                                row[name] = feat[name][j]
                        rows.append(row)
    ft.save(f"alignment_e{exp}", pd.DataFrame(rows))


def train():
    rows = []
    for r, group in pd.read_csv(ar.HERE / "alignment_e2.csv").groupby("resistance"):
        for feature in READERS:
            names = [f"{feature}_{k}" for k in (1, 2, 3)] if feature in ft.CHANNELS else [feature]
            a, b = [np.median(group[group.branch == branch][names].values) for branch in ["up", "down"]]
            rows.append(dict(resistance=r, feature=feature, up=a, down=b,
                             cutoff=(a+b)/2, sign=int(np.sign(b-a))))
    ft.save("alignment_training", pd.DataFrame(rows))


def score():
    data = pd.read_csv(ar.HERE / "alignment_e3.csv")
    rules = pd.read_csv(ar.HERE / "alignment_training.csv")
    results = []
    for (r, site), group in data.groupby(["resistance", "triplet"]):
        regions = [("target", TARGET, 0)]
        if r == 70:
            regions += [("far", DISTANT, 0)]
            regions += [("inner", TARGET[1:-1], d) for d in (-1, 0, 1)]
            regions += [(f"step{i}", [i], 0) for i in sorted(TARGET + DISTANT)]
        for fitted in ([70] if r == 70 else [55, 70]):
            for tag, idx, offset in regions:
                up = group[(group.branch == "up") & group.setting.isin(idx)]
                down = group[(group.branch == "down") & group.member.isin([203-i+offset for i in idx])]
                assert len(up) == len(down) == len(idx) * 8
                for rule in rules[rules.resistance == fitted].to_dict("records"):
                    key = rule["feature"]
                    if key != "alignment" and tag != "target":
                        continue
                    keys = [f"{key}_{i}" for i in range(1, 4)] if key in ft.CHANNELS else [key]
                    for name in keys:
                        a = int((~ft.prediction(up[name], rule)).sum())
                        b = int(ft.prediction(down[name], rule).sum())
                        results.append(dict(resistance=r, trained=fitted, triplet=site,
                                            region=tag, offset=offset, reader=name,
                                            per_branch=len(up), up_correct=a, down_correct=b,
                                            balanced=(a+b)/(2*len(up))))
    return pd.DataFrame(results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--short", action="store_true", help="use measured features only")
    args = parser.parse_args()
    ar.record("alignment_plan.json", {p: ar.file_hash(ar.HERE / p) for p in
                                     ["alignment_plan.md", "alignment.py", "scores.csv"]})
    sources = {}
    if not args.short:
        sweep(2, args.fetch, sources)
    train()
    ar.record("alignment_lock.json", {p: ar.file_hash(ar.HERE / p) for p in
                                      ["alignment_e2.csv", "alignment_training.csv", "alignment_plan.json"]})
    if not args.short:
        sweep(3, args.fetch, sources)
        old = json.loads((ar.HERE / "sources.json").read_text())
        assert not {p for p in sources.keys() & old.keys() if "_e3_" in p}
        all_inputs = {**old, **sources}
        assert len({v["rows_sha256"] for v in all_inputs.values()}) == len(all_inputs)
        ar.record("alignment_sources.json", sources)
    result = score()
    ft.save("alignment_scores", result)
    print(result[(result.region.isin(["target", "inner", "far"])) & (result.reader=="alignment")].to_string(index=False))
