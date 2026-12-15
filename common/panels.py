"""Build exact-exposure comparison panels. No photometric selection."""

import numpy as np
import pandas as pd

from archive import get_local, get_relay
from select_field import ROOT, SCR, TARGET
from series import FIELDS, audit, grid, residual, save, target_quarter

GROUPS = ["local", "near_relay", "far_relay"]
MINIMUM = {
    "local": 24,
    "near_relay": 2,
    "far_relay": 16,
    "nearest36": 24,
    "odd36": 24,
    "even36": 24,
}
TAGS = ("matched", "native")


def build(q, group, cats, downloads):
    columns = {
        name: [] for name in ["kic", "rank", "own", "valid", "good", "SAP", "PDC"]
    }
    members = cats[cats.group.eq(group)]
    qmeta = []
    obs = []
    for j, kic in enumerate(members.kepid):
        base = {"group": group, "kic": kic, "quarter": q.q}
        if group == "local":
            meta = (
                downloads[(downloads.kic == kic) & (downloads.quarter == q.q)]
                .iloc[0]
                .to_dict()
            )
            if meta["status"] != "same":
                obs.append(dict(**base, status=meta["status"]))
                continue
            raw = get_local(kic, q.q)
        else:
            raw, meta = get_relay(kic, q.q)
            if raw is None:
                obs.append(dict(**base, status="missing"))
                continue
            qmeta.append(meta)
        d = grid(raw, kic, q.cad)
        status = dict(
            **base,
            status="used",
            n_native=int(d["good"].sum()),
            n_matched=int((q.raw["good"] & d["good"]).sum()),
            column=np.nanmedian(d["MOM_CENTR1"]),
            row=np.nanmedian(d["MOM_CENTR2"]),
        )
        columns["kic"].append(kic)
        columns["rank"].append(j + 1)
        columns["own"].append(d["good"])
        columns["valid"].append(d["valid"])
        columns["good"].append(d["good"] & q.raw["good"])
        for tag in TAGS:
            good = d["good"] & q.raw["good"] if tag == "matched" else d["good"]
            for field in FIELDS:
                f = residual(d, field, good)
                for unit in ["z", "ppm"]:
                    columns.setdefault(f"{tag}_{field}_{unit}", []).append(f[unit])
                status[f"{tag}_{field}_sigma_ppm"] = f["scale"] / f["med"] * 1.0e6
        for field in ["SAP", "PDC"]:
            a = d[FIELDS[field]]
            columns[field].append(1.0e6 * (a / np.nanmedian(a[d["good"]]) - 1))
        obs.append(status)
    if columns["kic"]:
        np.savez_compressed(
            SCR / f"{group}_q{q.q}.npz",
            **{k: np.asarray(v) for k, v in columns.items()},
        )
    return obs, qmeta


def load(group, q):
    name = "local" if group in ["nearest36", "odd36", "even36"] else group
    with np.load(SCR / f"{name}_q{q}.npz") as f:
        rank = f["rank"]
        take = {
            "nearest36": rank <= 36,
            "odd36": rank % 2 == 1,
            "even36": rank % 2 == 0,
        }.get(group, np.ones(len(rank), dtype=bool))
        return {k: f[k][take] for k in f.files}


def main():
    cats = pd.read_csv(ROOT / "cohort.csv")
    dl = pd.read_csv(ROOT / "downloads.csv")
    obs, metadata = [], []
    qs = [target_quarter(i) for i in range(9, 17)]
    audit(qs)
    for q in qs:
        _, target = get_relay(TARGET, q.q)
        metadata.append(target)
        for group in GROUPS:
            if group == "local" and q.q not in (10, 15):
                continue
            r, m = build(q, group, cats, dl)
            obs.extend(r)
            metadata.extend(m)
            print(q.q, group, sum(x["status"] == "used" for x in r), flush=True)
    save(pd.DataFrame(obs), "coverage.csv")
    save(pd.DataFrame(metadata), "relay_files.csv")


if __name__ == "__main__":
    main()
