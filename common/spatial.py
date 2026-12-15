"""Spatial and background sensitivity checks on the two leading local windows."""

import numpy as np
import pandas as pd

from ensemble import center
from panels import load
from select_field import ROOT
from series import record, save, target_quarter


def plane(z, dx, dy):
    # A robust spatial plane addresses a systematic with a local gradient.
    valid = np.isfinite(z)
    if valid.sum() < 24:
        return np.nan
    x = np.column_stack([np.ones(len(dx)), dx, dy])[valid]
    y = z[valid]
    weight = np.ones(len(x))
    for _ in range(10):
        b = np.linalg.lstsq(x * weight[:, None], y * weight, rcond=None)[0]
        weight = np.sqrt(1.5 / np.maximum(np.abs(y - x @ b), 1.5))
    return b[0]


def local_profile(q, ep, p, f):
    # Compare original SAP and a sensitivity test adding the full estimated
    # local background back before the identical rolling median is computed.
    n = int(q.q)
    w = q.weights[ep]
    np.flatnonzero(w[0] > 0)
    active = np.flatnonzero(w.sum(axis=0) > 0)

    def row(method, y):
        d = record(w, y)
        return {
            "quarter": n,
            "episode": ep,
            "method": method,
            "field": f,
            "direct": d["mean_direct"],
            "contrast": d["mean_contrast"],
            "min_count": np.nan,
        }

    tab = pd.read_csv(ROOT / "coverage.csv")
    loc = (
        tab[(tab.group == "local") & (tab.quarter == n)].set_index("kic").loc[p["kic"]]
    )
    dx = loc.column.values - np.nanmedian(q.raw["MOM_CENTR1"])
    dy = loc.row.values - np.nanmedian(q.raw["MOM_CENTR2"])
    u = p[f"matched_{f}_ppm"]
    obs = q.target[f]["ppm"]
    records = [row("target", obs)]
    for label, idx in [
        ("all", np.arange(len(u))),
        ("nearest_row", np.argsort(np.abs(dy))[:24]),
        ("nearest_column", np.argsort(np.abs(dx))[:24]),
    ]:
        z, count, _ = center(u[idx], 12 if label != "all" else 24)
        r = row(label, z)
        r["min_count"] = np.min(count[active])
        records.append(r)
    y = np.full(len(q.cad), np.nan)
    y[active] = [plane(u[:, j] / 500, dx / 100, dy / 100) * 500.0 for j in active]
    records.append(row("plane", y))
    if f == "SAP":
        flux = q.raw["SAP_FLUX"] + q.raw["SAP_BKG"]
        flux[~q.raw["good"]] = np.nan
        roll = (
            pd.Series(flux).rolling(49, center=True, min_periods=7).median().to_numpy()
        )
        records.append(
            row("restore_background", (flux - roll) / q.target["SAP"]["med"] * 1.0e6)
        )
    return records


def main():
    rows = []
    for n, ep in [(10, 3), (15, 10)]:
        q = target_quarter(n)
        p = load("local", n)
        for f in ["PDC", "SAP", "background"]:
            rows.extend(local_profile(q, ep, p, f))
    d = pd.DataFrame(rows)
    save(d, "spatial.csv")
    print(
        d.pivot(index=["quarter", "field"], columns="method", values="direct")
        .round(1)
        .to_string()
    )


if __name__ == "__main__":
    main()
