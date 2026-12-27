"""Balanced validation sample from previously unexamined camera 3 targets."""

import sys
import time
from concurrent.futures import ThreadPoolExecutor

import acquire
import bridge
import numpy as np
import pandas as pd
import ramps
import scan
from scan import HERE


def selection():
    s = pd.read_csv(HERE / "stars.csv.gz").iloc[-970:]
    assert s.sha256.isna().all()
    ids = [
        part.tic.iloc[k]
        for _, part in s.groupby("ccd")
        for k in np.linspace(0, len(part) - 1, 64, dtype=int)
    ]
    return sorted(ids)


def download():
    acquire.SCR.mkdir(exist_ok=True)
    t = acquire.targets()
    q = t[t.TICID.isin(selection())]
    ids = q.TICID.tolist()
    if "--snapshot" in sys.argv:
        saved = pd.read_csv(HERE / "held_stars.csv.gz").dropna(subset=["sha256"])
        ids = saved.tic.tolist()
    errors = 0
    with ThreadPoolExecutor(3) as pool:
        for i in range(0, len(ids), 3):
            batch = list(pool.map(acquire.fetch, ids[i : i + 3]))
            if i % 24 == 0 or set(batch) - {"cached", "ok"}:
                print(i, batch, flush=True)
            errors += sum(msg not in ("cached", "ok") for msg in batch)
            if errors >= 2:
                break
            if errors and set(batch) - {"cached", "ok"}:
                time.sleep(30)
    s, b = acquire.collect(q)
    if "--snapshot" in sys.argv:
        assert saved.sha256.tolist() == s[s.tic.isin(ids)].sha256.tolist()
        pd.testing.assert_frame_equal(
            pd.read_csv(HERE / "held_bins.csv.gz"),
            b[b.tic.isin(ids)].reset_index(drop=True),
            check_exact=False,
            atol=1e-10,
            rtol=1e-10,
        )
    else:
        for name, d in [("held_stars", s), ("held_bins", b)]:
            d.to_csv(
                HERE / f"{name}.csv.gz", index=False, compression={"method": "gzip", "mtime": 0}
            )
    print("Downloaded", s.sha256.count())


def run():
    stars = pd.read_csv(HERE / "held_stars.csv.gz").set_index("tic")
    bins = pd.read_csv(HERE / "held_bins.csv.gz")
    assert selection() == stars.index.to_list() and stars.groupby("ccd").size().eq(64).all()
    assert stars.sha256.dropna().str.fullmatch("[a-f0-9]{64}").all()
    assert set(bins.tic) <= set(stars.dropna(subset=["sha256"]).index)
    assert not bins.duplicated(["tic", "quarter"]).any()
    assert bins["count"].min() >= 90
    rp = ramps.run(stars, bins)
    gap = bridge.run(stars, bins)
    counts = []
    actual = []
    for group, tic, crowd, scale, x in scan.grids(stars, bins):
        i, s = scan.locations(x, 8)
        supported = np.bincount(i, minlength=len(tic))
        for edge in [0, 1]:
            result, depth, *_ = scan.score(x, scale, i, s, 8, edge=edge)
            for sign, hit in result.items():
                for j in np.flatnonzero(hit.all(1)):
                    actual.append(
                        {
                            "group": group,
                            "tic": tic[i[j]],
                            "edge": edge,
                            "sign": sign,
                            "start": scan.T0 + s[j] / 4,
                            "sap": scan.SIGN[sign] * depth[j, 0],
                            "pdc": scan.SIGN[sign] * depth[j, 1],
                        }
                    )
        available = np.zeros(len(tic), int)
        gain = available.copy()
        lost = available.copy()
        for center in (24, 76):
            mask = s + 4 == center
            a, b = i[mask], s[mask]
            for offset in (0.0, 0.5):
                available[a] += 1
                u = scan.profile(center + offset, 8)
                q = x * (
                    1
                    - 0.1
                    * u[None, :, None]
                    * np.column_stack([crowd, np.ones(len(tic))])[:, None, :]
                )
                prev, after = [
                    scan.score(q, scale, a, b, 8, edge=e)[0]["fade"].all(1) for e in (0, 1)
                ]
                gain[a] += ~prev & after
                lost[a] += prev & ~after
        counts.append(
            pd.DataFrame(
                {
                    "group": group,
                    "tic": tic,
                    "boxes": supported,
                    "trials": available,
                    "gain": gain,
                    "lost": lost,
                }
            )
        )
    return {
        "held_counts": pd.concat(counts, ignore_index=True),
        "held_windows": pd.DataFrame(actual, columns=["group", "tic", "edge", "sign", "start", "sap", "pdc"]),
        "held_trials": rp["ramps"],
        "held_gap": gap["edges"].query("shift==0").reset_index(drop=True),
        "held_edges": gap["edge_events"].query("shift==0").reset_index(drop=True),
    }


if __name__ == "__main__":
    if "--acquire" in sys.argv:
        download()
    else:
        d = run()
        for key, v in d.items():
            v.to_csv(HERE / f"{key}.csv", index=False)
        print(d["held_windows"].head(10))
        print(d["held_gap"].to_string(index=False))
        print(
            d["held_counts"]
            .groupby("group")
            .agg({"tic": "size", "boxes": "sum", "trials": "sum", "gain": "sum", "lost": "sum"})
        )
        print(
            d["held_trials"]
            .groupby(["group", "hours", "depth"])[["n", "usable", "outer", "inner"]]
            .sum()
        )
