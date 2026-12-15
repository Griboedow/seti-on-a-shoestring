"""Fit on A and reload the saved fits for a disjoint B survey."""
import argparse
import hashlib
import json
import pandas as pd

from data import HERE, Visit, visits
from detector import forecast, validate


def observe(row):
    return Visit.load(row) if row.crowd >= 0.8 else None


def run(stage):
    a, b = visits()
    records = []
    path = HERE / "models.json"
    if stage == "forecast":
        saved = {}
        for tic, row in a.iterrows():
            summary, fitted = forecast(observe(row))
            summary.update(TICID=tic, sector=int(row.sector), crowd=row.crowd)
            saved[str(tic)] = [summary, fitted]
            records.append(summary)
        path.write_text(json.dumps(saved, separators=(",", ":"), allow_nan=False),
                        encoding="utf-8")
    else:
        saved = json.loads(path.read_text(encoding="utf-8"))
        for tic, row in b.iterrows():
            first, fitted = saved[str(tic)]
            assert first["sector"] == a.loc[tic].sector < row.sector
            visit = observe(row) if fitted else None
            result = validate(first, fitted, visit, [1231, tic])
            records.append(dict(TICID=tic, sector=int(row.sector), crowd=row.crowd,
                                period_a=first.get("period"), form=first.get("form"),
                                score_a=first.get("score"), **result))
    print("A model SHA-256", hashlib.sha256(path.read_bytes()).hexdigest())
    df = pd.DataFrame.from_records(records)
    df.to_csv(HERE / (stage+".csv"), index=False, float_format="%.10g")
    print(df.status.value_counts())
    print(df.groupby("status").score.agg(["min", "median", "max"]))
    if stage == "validate":
        print(df[["matched", "gains_ok", "passed"]].sum())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("forecast", "validate"))
    run(parser.parse_args().stage)
