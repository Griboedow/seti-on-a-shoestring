"""Train on experiment 2 and score the fixed readers on experiment 3."""
import argparse
import json

import numpy as np
import pandas as pd

import archive as ar
import features as ft


def training(center, fetch, sources):
    rows = []
    for r in (70, 55):
        sources.update(ar.obtain(r, 2, range(center-2, center+3), fetch))
        for feature, rule in ft.rules(r, center).items():
            rows.append(dict(resistance=r, feature=feature, **rule))
    ft.save("training", pd.DataFrame(rows))
    ar.record("training_lock.json", {p: ar.file_hash(ar.HERE / p) for p in
                                     ["selection.json", "training.csv", "evaluate.py"]})


def summarize(center, fetch, sources):
    rows = []
    for r in (70, 55):
        indices = list(range(center-2, center+3))
        if r == 70:
            indices.extend([max(center-15, 1), min(center+15, 101)])
        sources.update(ar.obtain(r, 3, indices, fetch))
        for i in sorted(indices):
            for branch, member in [("up", i), ("down", 203-i)]:
                x = ar.array(r, 3, member)
                for start in [0, 3]:
                    z = ft.compute(x[:, start:start+3])
                    for j in range(len(x) // ft.N):
                        row = dict(resistance=r, setting=i, branch=branch, member=member,
                                   triplet=start+1, block=j)
                        row.update({name: z[name][j] for name in ft.JOINT})
                        for name in ft.CHANNELS:
                            row.update({f"{name}_{c+1}": z[name][j, c] for c in range(3)})
                        rows.append(row)
    ft.save("blocks", pd.DataFrame(rows))
    if len({v["rows_sha256"] for v in sources.values()}) != len(sources):
        raise ValueError("Identical data prefixes found under different filenames")
    ar.record("sources.json", sources)


def scores(center):
    rules = pd.read_csv(ar.HERE / "training.csv")
    blocks = pd.read_csv(ar.HERE / "blocks.csv")
    out = []
    for (r, site), group in blocks.groupby(["resistance", "triplet"]):
        regions = [("target", range(center-2, center+3), 0)]
        if r == 70:
            regions += [("far", [max(1, center-15), min(101, center+15)], 0)]
            regions += [("inner", range(center-1, center+2), delta) for delta in [-1, 0, 1]]
            regions += [(f"step{i}", [i], 0) for i in sorted(group.setting.unique())]
        for trained in ([70] if r == 70 else [55, 70]):
            for tag, idx, offset in regions:
                up = group[(group.branch == "up") & group.setting.isin(idx)]
                down = group[(group.branch == "down") & group.setting.isin([i-offset for i in idx])]
                assert len(up) == len(down) == len(idx) * 8
                for rule in rules[rules.resistance == trained].to_dict("records"):
                    key = rule["feature"]
                    if key != "lock" and tag != "target":
                        continue
                    for k in ([key] if key in ft.JOINT else [f"{key}_{i}" for i in range(1, 4)]):
                        a = int((~ft.prediction(up[k], rule)).sum())
                        b = int(ft.prediction(down[k], rule).sum())
                        out.append(dict(resistance=r, trained=trained, triplet=site,
                                        region=tag, offset=offset, reader=k,
                                        per_branch=len(up), up_correct=a, down_correct=b,
                                        balanced=(a+b)/(2*len(up))))
    return pd.DataFrame(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="retrieve missing range prefixes")
    parser.add_argument("--short", action="store_true", help="use measured validation features only")
    args = parser.parse_args()
    center = json.loads((ar.HERE / "selection.json").read_text())["center"]
    if not args.short:
        assert center == ft.selection(args.fetch)
        sources = ar.obtain(70, 2, ar.COARSE, args.fetch)
        training(center, args.fetch, sources)
        summarize(center, args.fetch, sources)
    result = scores(center)
    ft.save("scores", result)
    print(result[(result.region.isin(["target", "inner", "far"])) & (result.reader=="lock")].to_string(index=False))
