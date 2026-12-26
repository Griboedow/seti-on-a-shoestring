"""Audit all isolated optical events that did not satisfy the coadd threshold."""
import numpy as np
import pandas as pd

from contrast import ROOT, detect, load
from survey import load as tables


def events():
    data, groups = tables()
    frames = data["coverage"]
    ids = frames[(frames.status=="ok") & ((frames.dip_optical>0)|(frames.peak_optical>0))]
    entries = ids[["tic", "sector", "group"]].merge(
        data["files"], on=["tic", "sector"], validate="one_to_one")
    rows = []
    for entry in entries.itertuples():
        r, a = load(entry)
        for sign in [1, -1]:
            result = detect(r, a, np.arange(len(a["c"])), sign)
            for i in np.flatnonzero(result["optical"] & ~result["lost"]):
                rows.append(dict(tic=entry.tic, sector=entry.sector, sign=sign,
                                 cadence=a["c"][i], btjd=a["t"][i], depth=result["depth"][i],
                                 missing=result["loss"][i], ratio=result["loss"][i]/result["depth"][i],
                                 z=result["loss"][i]/r["sl"], auxiliary=a["aux"][i]))
    table = pd.DataFrame(rows)
    assert len(table) == frames.dip_optical.sum()+frames.peak_optical.sum()-frames.dip_loss.sum()-frames.peak_loss.sum()
    table.to_csv(ROOT/"rejected.csv", index=False, float_format="%.12g")
    print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    events()
