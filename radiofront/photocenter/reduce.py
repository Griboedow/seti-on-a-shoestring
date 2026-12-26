"""Find quartets on stellar targets without using their displacement vectors."""

import csv
import gzip
import re
import sys
from collections import defaultdict
from datetime import datetime, timedelta
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from fetch import source


def load():
    stars = source(
        23875628,
        "stars.dat",
        "be96f1750269b52840e9d27de6f2b0e68010645baf155906b7672046b2868aaa",
    )
    radio = source(
        23875628,
        "radio.dat",
        "35d47d600cc0fba57ddc5aa864ed7c3590e9c23c64c271d3881cc383ee78db38",
    )
    with (HERE.parent / "thirds" / "scores.csv").open() as f:
        previous = {r["star"] for r in csv.DictReader(f)}
    assert len(previous) == 148
    catalog = {}
    for s in stars.read_text().splitlines():
        star = s[:10]
        if star in previous or float(s[421:424]) or s[11:20].strip() != "GaiaDR3":
            continue
        if not (s[139:148].strip() and s[157:166].strip() and s[123:131].strip()):
            continue
        values = {
            "ra0": float(s[70:88]),
            "dec0": float(s[96:115]),
            "pmra": float(s[139:148]),
            "pmdec": float(s[157:166]),
            "parallax": float(s[123:131]),
        }
        if np.isfinite(list(values.values())).all():
            catalog[star] = values
    rows = defaultdict(list)
    with radio.open() as f:
        for i, s in enumerate(f, 1):
            star = s[:10]
            if (
                star not in catalog
                or s[552:571].strip() != "ASKAP"
                or s[473:491].strip() != "Detection"
            ):
                continue
            block = re.fullmatch(r"ASKAP-([0-9]+)", s[70:255].strip())
            vtype = s[492:510].strip()
            if block is None or vtype not in (
                "Detection",
                "Aegean detection",
                "Aegean upper limit",
            ):
                continue
            try:
                obs = datetime.fromisoformat(s[256:279].strip()) + timedelta(
                    seconds=float(s[280:289]) / 2
                )
                freq = float(s[346:353])
                flux = float(s[354:362])
                v = float(s[511:518])
                pos = {
                    "ra": float(s[290:310]),
                    "dec": float(s[311:331]),
                    "era": float(s[332:338]),
                    "edec": float(s[339:345]),
                }
            except ValueError:
                continue
            if (
                flux <= 0
                or freq <= 0
                or not np.isfinite([freq, flux, v, *pos.values()]).all()
            ):
                continue
            limit = vtype == "Aegean upper limit"
            if limit:
                high = min(1.0, max(0.08, 5 * abs(v) / (3 * flux)))
                low = -high
            else:
                high = low = np.clip(v / flux, -1.0, 1.0)
            rows[star].append(
                dict(
                    star=star,
                    row=i,
                    block=int(block[1]),
                    radius=float(s[11:31].strip() or "nan"),
                    obs=obs,
                    frequency=freq,
                    I=flux,
                    V=v,
                    limit=int(limit),
                    low=low,
                    high=high,
                    bmin=float(s[403:411].strip() or "nan"),
                    **pos,
                    **catalog[star],
                )
            )
    return rows


def compare(rows):
    for a, b in combinations(rows, 2):
        if (
            a["frequency"] != b["frequency"]
            or a["block"] == b["block"]
            or a["obs"].date() == b["obs"].date()
        ):
            continue
        low, high = sorted((a, b), key=lambda r: r["low"])
        gap = high["low"] - low["high"]
        if gap >= 0.10:
            yield gap, low, high


def quartet(rows):
    best = None
    for (a, l, h), (b, u, v) in combinations(compare(rows), 2):
        entries = (l, h, u, v)
        if (
            len({r["block"] for r in entries}) < 4
            or len({r["obs"].date() for r in entries}) < 4
        ):
            continue
        dt = abs(l["obs"] - h["obs"]) + abs(u["obs"] - v["obs"])
        rank = (
            -min(a, b),
            -a - b,
            dt.total_seconds(),
            tuple(r["row"] for r in entries),
        )
        if best is None or rank < best[0]:
            best = rank, entries
    return best


def run():
    data = load()
    all_visits = pd.DataFrame([r for group in data.values() for r in group])
    raw = all_visits.to_csv(index=False).encode()
    (HERE / "visits.csv.gz").write_bytes(gzip.compress(raw, mtime=0))
    print(len(data), "stars with", len(all_visits), "visits")
    select(all_visits)


def select(all_visits):
    all_visits = all_visits.copy()
    all_visits["obs"] = pd.to_datetime(all_visits.obs, format="mixed")
    best = [quartet(g.to_dict("records")) for _, g in all_visits.groupby("star")]
    choices = sorted((r for r in best if r is not None), key=lambda r: r[0])
    kept = []
    used = set()
    for _, rows in choices:
        blocks = {r["block"] for r in rows}
        if blocks.isdisjoint(used):
            kept.extend(rows)
            used.update(blocks)
    print(len(choices), "candidates,", len(used) // 4, "disjoint quartets")
    return pd.DataFrame(kept)


if __name__ == "__main__":
    run()
