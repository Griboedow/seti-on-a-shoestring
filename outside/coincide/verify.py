"""Verify close scan IDs against individual W2 frames and check exposure gaps."""
from match import ROOT, compute
import pandas as pd
import numpy as np

summary, pairs = compute()
for name, data in [("summary", summary), ("pairs", pairs)]:
    saved = pd.read_csv(ROOT / (name + ".csv"))
    pd.testing.assert_frame_equal(data, saved, check_dtype=False, atol=1e-6, rtol=0)
frames = pd.read_csv(ROOT / "../../phase/neowise.csv",
                     usecols=["scan_id", "frame_num", "band", "source", "mjd", "bjd"])
frames = frames.query("source=='LHS1817' and band==2")
close = pairs.merge(frames[frames.scan_id.isin(pairs.scan_id)], on="scan_id",
                    validate="many_to_one", how="left")
assert len(close) == 63 and close.bjd.notna().all()
np.testing.assert_allclose(close.bjd, close.ir_bjd, rtol=0, atol=0.06/86400)
m = close[close.series == "MEarth"].copy()
m["edge_gap_s"] = abs(m.dt_s) - (m.optical_s + 7.7) / 2
assert m.edge_gap_s.min() > 89
near = m[m.dt_s.abs() <= 900]
print(near.groupby(["scan_id", "frame_num", "label"]).size())
print(near.loc[near.edge_gap_s.idxmin()].to_string())
print("TESS minimum days", summary.nearest_seconds.iloc[-1]/86400)
