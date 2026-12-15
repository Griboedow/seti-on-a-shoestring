"""Fit scalar readers on matched training events, then score the later events."""
import argparse
import json

import numpy as np
import pandas as pd

import daily
import match
import monitor as mon

TRAIN = {"C": [1998, 2002, 2004], "BAT": [2007]}
TEST = {"C": [2007, 2010], "BAT": [2010]}
CONTROLS = [2006, 2008, 2009]
PREFIX = {3: "", 1: "daily_"}


def data(days, instrument, years):
    name = PREFIX[days]
    pairs = pd.read_csv(mon.HERE / (name+"pairs.csv"))
    pairs = pairs[pairs.year.isin(years)]
    grid = pd.read_csv(mon.HERE / (name+"bins.csv"))
    grid = (match.history if days == 3 else daily.history)(grid).set_index("mjd")
    rows = []
    for p in pairs.itertuples():
        a, b = grid.loc[p.early], grid.loc[p.late]
        if not np.isfinite([a[instrument], b[instrument]]).all():
            continue
        for side, row in enumerate([a, b]):
            rows.append(dict(year=p.year, pair=p.pair, early=1-side, mjd=row.name,
                             directed=p.directed, factor=p.factor, B=row.B,
                             H=row[instrument], lag6=row.lag6, lag12=row.lag12, lag24=row.lag24))
    return pd.DataFrame(rows)


def design(df, name):
    x = [np.ones(len(df)), df.B]
    if name == "drift":
        x.append((df.mjd-53000)/365.25)
    elif name.startswith("lag"):
        x.append(df[name])
    return np.column_stack(x)


def values(df, model):
    predictions = {k: design(df, fit["feature"]) @ fit["beta"] for k, fit in model["linear"].items()}
    v = dict(ratio=df.H/df.B, brightness=df.B, date=df.mjd, residual=(df.H-predictions["lag"])/df.B)
    v.update({k: p/df.B for k, p in predictions.items()})
    return pd.DataFrame(v)


def fit(df):
    fits = {}
    for name in ["instant", "drift", "lag6", "lag12", "lag24"]:
        x = design(df, name)
        beta = np.linalg.lstsq(x, df.H, rcond=None)[0]
        fits[name] = dict(feature=name, beta=beta.tolist(), sse=float(np.sum((df.H-x@beta)**2)))
    best = min(["lag6", "lag12", "lag24"], key=lambda k: fits[k]["sse"])
    result = dict(training_pairs=len(df)//2, linear=dict(instant=fits["instant"], drift=fits["drift"],
                                                         lag=fits[best]), thresholds={})
    for key, x in values(df, result).items():
        a, b = [float(x[df.early == i].median()) for i in [1, 0]]
        sign = 1 if key in ("ratio", "residual") else int(np.sign(a-b))
        result["thresholds"][key] = dict(early=a, late=b, cutoff=(a+b)/2, sign=sign)
    return result


def train():
    rows = {}
    for d in PREFIX:
        for inst in TRAIN:
            rows[f"{d}_{inst}"] = fit(data(d, inst, TRAIN[inst]))
    return rows


def decisions(models):
    all_rows = []
    for d in PREFIX:
        for inst in TRAIN:
            model = models[f"{d}_{inst}"]
            df = data(d, inst, TEST[inst] + CONTROLS)
            fv = values(df, model)
            df["days"], df["instrument"] = d, inst
            df["ratio"] = fv.ratio
            for key, rule in model["thresholds"].items():
                df[key+"_vote"] = ((fv[key]-rule["cutoff"]) * rule["sign"] > 0).astype(int)
            all_rows.append(df)
    return pd.concat(all_rows, ignore_index=True)


def order(x):
    delta = x.to_numpy()[::2] - x.to_numpy()[1::2]
    return float(np.mean((delta > 0).astype(float) + .5*(delta == 0)))


def scores(df):
    out = []
    for (days, inst, year), event in df.groupby(["days", "instrument", "year"]):
        for scope, rows in [("all", event), ("tight", event[event.factor <= 1.05]),
                            ("directed", event[event.directed])]:
            if rows.empty:
                continue
            assert np.array_equal(rows.early.to_numpy(), np.tile([1, 0], len(rows)//2))
            status = dict(days=days, instrument=inst, year=year, scope=scope,
                          pairs=len(rows)//2, ordered_ratio=order(rows.ratio),
                          ordered_H=order(rows.H), ordered_B=order(rows.B),
                          early_correct=int(rows[rows.early == 1].ratio_vote.sum()),
                          late_correct=int((1-rows[rows.early == 0].ratio_vote).sum()),
                          nonpositive_H=int((rows.H <= 0).sum()))
            for k in rows.columns:
                if k.endswith("_vote"):
                    status[k[:-5]] = float((rows[k] == rows.early).mean())
            status["margin"] = status["ratio"] - max(status[k] for k in
                                 ("brightness", "date", "instant", "drift", "lag"))
            out.append(status)
    return pd.DataFrame(out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=["train", "test"])
    step = p.parse_args().step
    if step == "train":
        mon.pin("models.json", train())
    mon.lock("training_lock.json", ["acquisition.json", "daily_lock.json", "reader.py",
                                    "sources.json", "bins.csv", "pairs.csv", "daily_bins.csv",
                                    "daily_pairs.csv", "daily_coverage.csv", "models.json"])
    if step == "test":
        v = decisions(json.loads((mon.HERE / "models.json").read_text()))
        mon.save("decisions.csv", v)
        report = scores(v)
        mon.save("scores.csv", report)
        print(report.to_string(index=False))
