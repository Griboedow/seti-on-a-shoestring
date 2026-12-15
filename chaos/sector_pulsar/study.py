"""Per-block forecast results, full search attrition and paired additive replays."""
import csv
import json
import numpy as np
from receiver import HERE, ORDERS, scan, forecast, sensitivity
from reduce import reduction, pin, ranges

OUTPUTS = ["lock.json", "HI.npz", "study.py", "sky.csv", "attrition.csv", "sensitivity.csv"]


def run_sky(bins, fields):
    r = scan(fields)
    f = json.loads((HERE/"forecast.json").read_text())
    got = forecast(r, bins)
    assert len(f) == len(got)
    for left, right in zip(f, got):
        for key in ("bin", "order", "eligible"):
            assert left[key] == right[key]
        for key in ("score", "phi"):
            np.testing.assert_allclose(left[key], right[key], atol=1e-12)
    sky, attrition = [], []
    for j, stage in enumerate("GHI"):
        sub = (slice(None), slice(0, j+1))
        power = r["power"][sub].all(axis=1)
        projection = r["projections"][sub].all(axis=1)
        core = r["core"][sub].all(axis=1)
        wide = r["spread"][sub].all(axis=1)
        accepted = r["ok"][sub].all(axis=1)
        attrition.append(dict(through=stage, power_bins=int(power.sum()),
                              projection_pairs=int(projection.sum()),
                              power_projection_pairs=int((power & projection).sum()),
                              plus_contrast=int(core.sum()), plus_width=int(wide.sum()),
                              plus_raw=int(accepted.sum()),
                              bins=int(accepted.any(axis=1).sum()),
                              frozen_order_bins=int((accepted & (r["pick"][:, None] == ORDERS)).sum())))
        for pos, ref in enumerate(f):
            i = np.searchsorted(bins, ref["bin"])
            h = ref["order"]-1
            mhz = 438+20*ranges.NU.ravel()[bins[i]]
            vals = {k:float(r[k][i, j, h]) for k in ("a", "b", "off_a", "off_b", "width")}
            sky.append(dict(rank=pos+1, block=stage, bin=ref["bin"], mhz=mhz, order=h+1,
                            ratio=r["ratio"][i, j, 0], raw=r["raw"][i, j, 0],
                            **vals, passed=int(r["ok"][i, j, h])))
    return r, sky, attrition


def rows(raw=False):
    bins, fields = reduction(raw)
    r, sky, attrition = run_sky(bins, fields)
    return {"sky.csv":sky, "attrition.csv":attrition, "sensitivity.csv":sensitivity(r, bins)}


if __name__ == "__main__":
    for key, items in rows().items():
        with (HERE/key).open("w", newline="") as fp:
            writer = csv.DictWriter(fp, fieldnames=list(items[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(items)
    pin("outputs.json", OUTPUTS, create=True)
