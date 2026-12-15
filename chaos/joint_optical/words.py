"""Descriptive decomposition of the checked words after the six-sector test."""
import gzip
import json

import numpy as np
import pandas as pd

from survey import HERE, load, write_table
from receiver import BLOCK, codes, extract
from persistence import TIC
from singles import at_period


def main():
    a, _ = json.loads(gzip.decompress((HERE/"models.json.gz").read_bytes()))[str(TIC)]
    d = pd.read_csv(HERE/"persistence.csv")
    records = []
    for r in pd.read_csv(HERE/"extra.csv").to_dict("records"):
        v = load(dict(r, sample="new", later=True))
        target = d[(d.sector == r["sector"]) & (~d.probe)].iloc[0]
        y, positions = extract(v, at_period(v, a["period"]))
        g = codes(y, positions, a)
        assert all(g[k] == target[k] for k in ("width", "offset", "bad", "words"))
        words = np.lib.stride_tricks.sliding_window_view(y[0] > 0, 6, axis=1)
        keep = (positions[:, None]+np.arange(BLOCK-5)) % 6 == g["offset"]
        w = words[keep]
        value = w @ (2**np.arange(5, -1, -1))
        histogram = np.bincount(value, minlength=64)
        assert len(w) == g["words"] and sum(w.sum(axis=1) % 2) == g["bad"]
        for i, n in enumerate(histogram):
            records.append(dict(sector=r["sector"], word=format(i, "06b"), count=int(n),
                                ones=i.bit_count(), even=i.bit_count() % 2 == 0,
                                constant=i in (0, 63)))
    write_table("words.csv", records)
    print(pd.DataFrame(records).groupby(["constant", "even"])["count"].sum())


if __name__ == "__main__":
    main()
