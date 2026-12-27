"""Flag a scan whenever any contributing exposure fails the chosen core test."""
import numpy as np
import pandas as pd
from select_frames import ROOT, PROJECT, check

VETO = 1504706175 | (1 << 26)
LEVELS = ["nearest", "r10", "r15", "r20"]


def flags(pixels, frames):
    grouped = pixels.groupby("frame")
    assert grouped.size().eq(49).all()
    r = np.hypot(pixels.x-pixels.x0, pixels.y-pixels.y0)
    bad = (~np.isfinite(pixels.value)) | ((pixels["mask"] & VETO) != 0)
    central = pixels.loc[r.groupby(pixels.frame).idxmin()]
    table = frames.copy()
    table["verified"] = table.index.isin(central.frame)
    small = central.set_index("frame")
    table["nearest_mask"] = small["mask"]
    table["nearest_nan"] = ~np.isfinite(small.value)
    table["nearest"] = bad.loc[central.index].set_axis(central.frame)
    table["bad_distance"] = r[bad].groupby(pixels.frame[bad]).min()
    for name, limit in zip(LEVELS[1:], [1.,1.5,2.]):
        table[name] = table.bad_distance <= limit
    for name in LEVELS:
        table[name] = table.verified & table[name]
    return table


def main():
    frames = pd.read_csv(ROOT / "frames.csv")
    check(frames)
    table = flags(pd.read_csv(ROOT / "pixels.csv.gz"), frames)
    key = table.groupby("scan_id")
    scans = key[LEVELS].any()
    scans["verified"] = key.verified.all()
    scans["frames"] = key.size()
    target = pd.read_csv(PROJECT / "floor/target.csv").query("run == 'neo'")
    d = target.merge(pd.read_csv(PROJECT / "five/remnant/scales.csv"),
                     on="scan_id", validate="one_to_one").merge(scans,on="scan_id",validate="one_to_one")
    assert len(d) == 289 and d.n_all.min() >= 10
    d["cell"] = 2*(d.visit >= 12).astype(int) + d.visit % 2
    table.to_csv(ROOT / "flags.csv",index=False,float_format="%.12g")
    d.to_csv(ROOT / "scans.csv",index=False,float_format="%.15g")
    print("verified frames",table.verified.sum(),"flagged",table[LEVELS].sum().to_dict())
    print("verified scans",d.verified.sum(),"flagged",d[LEVELS].sum().to_dict())
    print(d.groupby("visit")[LEVELS].sum())


if __name__ == "__main__":
    main()
