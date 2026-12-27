"""Combine the independent nominations before getting any ZTF fluxes."""

from hashlib import sha256

import pandas as pd
from scan import HERE


def combined(full, edges, ramps):
    keep = ["group", "tic", "sign", "start", "width", "sap_depth", "pdc_depth"]
    parts = [full[keep].assign(kind="continuous")]
    gap = edges[edges["shift"] == 0].drop_duplicates(["tic", "sign"])
    if len(gap):
        parts.append(gap[keep].assign(kind="gap"))
    if len(ramps):
        parts.append(ramps[keep].assign(kind="ramps"))
    return pd.concat(parts, ignore_index=True)


if __name__ == "__main__":
    out = combined(
        pd.read_csv(HERE / "continuous.csv"),
        pd.read_csv(HERE / "edge_events.csv"),
        pd.read_csv(HERE / "ramp_events.csv"),
    )
    data = out.to_csv(index=False).encode()
    (HERE / "forecast.csv").write_bytes(data)
    (HERE / "forecast.sha256").write_text(sha256(data).hexdigest() + "  forecast.csv\n")
    print(out.to_string(index=False))
