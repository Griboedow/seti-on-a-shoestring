"""Freeze the CSI 2264 sky sample and timings. No photometric values are read."""

import hashlib
import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
START, SPLIT, END = 55898.8, 55913.4, 55928.0
TARGET_CLASSES = ["D", "QPD"]
CONTROL_CLASSES = ["N", "P", "QPS"]
MINDAY = 1.0 / 1440


def query(sql):
    SCR.mkdir(parents=True, exist_ok=True)
    file = SCR / (hashlib.sha256(sql.encode()).hexdigest()[:20] + ".csv")
    if not file.exists():
        print(sql[:90], flush=True)
        for pause in [0.0, 12.0, 45.0]:
            time.sleep(pause)
            try:
                reply = requests.get(
                    TAP,
                    params={
                        "QUERY": sql,
                        "LANG": "ADQL",
                        "FORMAT": "csv",
                        "REQUEST": "doQuery",
                        "MAXREC": 350000,
                    },
                    timeout=(12, 120),
                )
                reply.raise_for_status()
                if not reply.content.startswith((b"mon,", b"csimon_id,")):
                    raise ValueError(f"Unexpected response for {sql[:90]}")
                file.write_bytes(reply.content)
                break
            except (ValueError, requests.RequestException) as exc:
                print(str(exc)[:240], flush=True)
                if pause == 45.0:
                    raise
        time.sleep(2.0)
    df = pd.read_csv(
        io.BytesIO(file.read_bytes()),
        dtype={"csimon_id": str, "mon": str, "twomass": str, "corot05": str},
    )
    if len(df) >= 350000:
        raise ValueError("TAP result may be incomplete")
    return df


def selection():
    names = ",".join("'" + k + "'" for k in TARGET_CLASSES + CONTROL_CLASSES)
    tbl = query(
        f"SELECT mon,twomass,corot05,lctype_corot,spt,binary,ra,dec FROM csi2264t1 WHERE lctype_corot IN ({names}) ORDER BY mon"
    )
    assert tbl.mon.is_unique
    tbl["role"] = np.where(
        tbl.lctype_corot.isin(TARGET_CLASSES), "dipper", "comparison"
    )
    assert (tbl.role == "dipper").sum() == 35
    return tbl


def time_query(targets, table):
    ids = ",".join("'" + v + "'" for v in targets)
    cols = "csimon_id,hmjd"
    if table == 3:
        cols += ",flag_i1,flag_i2"
    assert table in (2, 3) and "mag" not in cols
    sql = f"SELECT {cols} FROM csi2264t{table} WHERE csimon_id IN ({ids}) AND hmjd BETWEEN {START} AND {END}"
    return query(sql).sort_values(["csimon_id", "hmjd"])


def nearest(t, array):
    pos = np.searchsorted(array, t)
    a = array[np.maximum(pos - 1, 0)]
    b = array[np.minimum(pos, len(array) - 1)]
    return np.where(abs(t - a) <= abs(t - b), a, b)


def pair(ir1, ir2, opt):
    # A unique IRAC match within 30 minutes. Use the closest pair first.
    # Both infrared timestamps require nearby optical coverage.
    if min(len(ir1), len(ir2), len(opt)) == 0:
        return np.empty((0, 5))
    i, j = np.where(np.abs(ir1[:, None] - ir2[None, :]) <= 30 * MINDAY)
    v = ir1[i]
    w = ir2[j]
    ov = nearest(v, opt)
    ow = nearest(w, opt)
    keep = (abs(v - ov) <= 10 * MINDAY) & (abs(w - ow) <= 10 * MINDAY)
    chosen = []
    used = set()
    for k in np.lexsort((w, v, abs(v - w))):
        if not keep[k] or (1, i[k]) in used or (2, j[k]) in used:
            continue
        used.update([(1, i[k]), (2, j[k])])
        chosen.append(((v[k] + w[k]) / 2, v[k], w[k], ov[k], ow[k]))
    return np.array(sorted(chosen), float).reshape(-1, 5)


def anchors(t):
    # A trial optical minimum needs infrared coverage in its core and both shoulders.
    dt = t[None, :] - t[:, None]
    return ((dt >= -0.68) & (dt <= -0.36)).sum(axis=1) >= 2, (
        (dt >= 0.36) & (dt <= 0.68)
    ).sum(axis=1) >= 2


def main():
    tbl = selection()
    print(tbl.lctype_corot.value_counts())
    rows = []
    pairs = []
    for role, block in tbl.groupby("role", sort=False):
        for start in range(0, len(block), 32):
            names = block.mon.tolist()[start : start + 32]
            optical = time_query(names, 2)
            ir = time_query(names, 3)
            print(
                role,
                len(optical),
                len(ir),
                ir.groupby(["flag_i1", "flag_i2"], dropna=False).size().to_dict(),
                flush=True,
            )
            for name in names:
                oo = optical.loc[optical.csimon_id == name]
                ii = ir.loc[ir.csimon_id == name]
                for half, left, right in [
                    ("early", START, SPLIT),
                    ("reserve", SPLIT, END),
                ]:
                    a = oo.loc[(oo.hmjd >= left) & (oo.hmjd < right)]
                    b = ii.loc[(ii.hmjd >= left) & (ii.hmjd < right)]
                    o = np.unique(a.hmjd)
                    v = np.unique(b.loc[b.flag_i1 == 1, "hmjd"])
                    w = np.unique(b.loc[b.flag_i2 == 1, "hmjd"])
                    p = pair(v, w, o)
                    t = p[:, 0]
                    before, after = anchors(t)
                    can = before & after
                    # Non-overlapping windows represent opportunity, not observed dips.
                    n = 0
                    last = -1e9
                    for ct in t[can]:
                        if ct - last > 1.36:
                            n += 1
                            last = ct
                    rows.append(
                        {
                            "mon": name,
                            "role": role,
                            "half": half,
                            "optical": len(o),
                            "ir36": len(v),
                            "ir45": len(w),
                            "paired": len(t),
                            "anchors": int(sum(can)),
                            "max_disjoint": n,
                        }
                    )
                    for valid, record in zip(can, p):
                        pairs.append((name, half, *record, valid))
    coverage = pd.DataFrame(rows).sort_values(["mon", "half"])
    timing = pd.DataFrame(
        pairs,
        columns=["mon", "half", "hmjd", "ir36", "ir45", "opt36", "opt45", "anchor"],
    ).sort_values(["mon", "hmjd"])
    passed = (
        (coverage.paired >= 60)
        & (coverage.anchors >= 40)
        & (coverage.max_disjoint >= 5)
    )
    tbl["timing_eligible"] = tbl.mon.map(passed.groupby(coverage.mon).all())
    # For every trial, count nonvariable comparison anchors in a common time window.
    timing["n_quiet"] = 0
    for half, group in timing.groupby("half"):
        quiet = tbl.loc[(tbl.lctype_corot == "N") & tbl.timing_eligible, "mon"]
        for name, c in group[group.mon.isin(quiet) & group.anchor].groupby("mon"):
            t = group.hmjd.to_numpy()
            near = (abs(t - nearest(t, c.hmjd.to_numpy())) <= 45 * MINDAY) & (
                group.mon != name
            ).to_numpy()
            timing.loc[group.index, "n_quiet"] += near.astype(int)
    print(tbl.groupby(["role", "lctype_corot", "timing_eligible"]).size().to_string())
    print(coverage.groupby(["role", "half"]).sum(numeric_only=True).to_string())
    print("Ineligible", tbl.loc[~tbl.timing_eligible, "mon"].to_list())
    tbl.to_csv(ROOT / "selection.csv", index=False, lineterminator="\n")
    coverage.to_csv(ROOT / "coverage.csv", index=False, lineterminator="\n")
    timing.to_csv(
        ROOT / "times.csv.gz",
        index=False,
        lineterminator="\n",
        float_format="%.8f",
        compression={"method": "gzip", "mtime": 0},
    )


if __name__ == "__main__":
    main()
