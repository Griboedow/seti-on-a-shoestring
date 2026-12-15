"""Exploratory wider kernel after measuring the MLc1 profile in the target."""

import pandas as pd

import beyond
import copies
from external import external_metadata
from fetch import ROOT


def run():
    results = []
    for rec in external_metadata():
        rows, _ = beyond.evaluate(rec, broad=True)
        results += rows
    d = pd.DataFrame(results)
    d.to_csv(ROOT / "extra_broad.csv", index=False, float_format="%.8f")
    print(d.to_string(index=False), flush=True)
    stats, peaks = copies.evaluate("mlc1", broad=True)
    pd.DataFrame(stats).to_csv(
        ROOT / "copies_broad.csv", index=False, float_format="%.7f"
    )
    print(pd.DataFrame(stats).to_string(index=False), flush=True)
    print(pd.DataFrame(peaks).query("rank<=3").to_string(index=False), flush=True)


if __name__ == "__main__":
    run()
