"""Freeze three-visit MLc1 predictions using just previous products and the hit list."""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
CLOCK = 10_230_000.0
COARSE = 2_929_687.5
NODE = 187_500_000.0
NATIVE = 2**20
CAD = (
    pd.read_csv(ROOT.parent / "ridges" / "crosscheck.csv")
    .query("candidate == 'mlc1'")
    .sort_values("scan")
    .reset_index(drop=True)
)
ON = CAD.iloc[::2]
DT = CAD.tsamp.iloc[0]
STEP = CAD.channel_hz.iloc[0]
TOP = CAD.fch1.iloc[0] * 1e6
PROFILES = (
    pd.read_csv(ROOT.parent / "fastdrift" / "profiles.csv")
    .query("candidate=='mlc1'")
    .sort_values("scan")
)
F = PROFILES.offset_hz.to_numpy() + CAD.mid_MHz.iloc[0] * 1e6
V = PROFILES.slope.to_numpy()
SIGMA = PROFILES.sigma_hz.to_numpy()
REL_TIME = (np.arange(16) - 7.5) * DT
MID = PROFILES.t.to_numpy()
CONTROL = [("A", 114), ("B", 114), ("C", 118), ("A", 153), ("A", 155)]


def block(x):
    return int(np.rint((TOP - x) / STEP)) // NATIVE


def hits():
    """Choose only the six requested scans from the local 2017 data reduction."""
    scans = pd.read_csv(ROOT.parent / "network" / "scans.csv")
    chosen = CAD.other_scan.to_numpy()
    source = ROOT.parent / "ridges" / "scratch" / "cadences.npz"
    if source.is_file():
        with np.load(source) as arc:
            atlas = pd.DataFrame(dict(arc)).query("scan in @chosen")
    else:
        parts = []
        for path in sorted((ROOT.parent / "network" / "reduced").glob("*.npz")):
            with np.load(path) as a:
                st = int(a["start"])
                n = len(a["freq"])
                if (
                    st + n <= scans.start.iloc[chosen].min()
                    or st >= scans.stop.iloc[chosen].max()
                ):
                    continue
                rows = st + np.arange(n)
                ids = np.searchsorted(scans.stop.to_numpy(), rows, side="right")
                take = np.isin(ids, chosen)
                parts.append(
                    pd.DataFrame(
                        {
                            "scan": ids[take],
                            "row": rows[take],
                            "freq": a["freq"][take],
                            "drift": a["drift"][take],
                            "snr": a["snr"][take],
                        }
                    )
                )
        if not parts:
            raise FileNotFoundError(
                "Run ../network/prepare.py or ../ridges/catalogue.py for the hit list"
            )
        atlas = pd.concat(parts)
    atlas = atlas.astype({"freq": "f8", "snr": "f8", "drift": "f8"})
    atlas["mid"] = atlas.freq + 8 * DT * atlas.drift
    for ix in chosen:
        assert (
            len(atlas[atlas.scan == ix]) == scans.stop.iloc[ix] - scans.start.iloc[ix]
        )
    return [
        atlas[atlas.scan == ix].sort_values("mid").reset_index(drop=True)
        for ix in chosen
    ]


def references():
    """Exploratory anchors fixed from conspicuous hits, not from HDF5 tests."""
    q = hits()[::2]
    selected = []
    for group, k, expected in [
        ("A", 116, [1600, 1300, 1000]),
        ("B", 116, [-30, -390, -740]),
        ("C", 115, [2558, 2497, 2402]),
    ]:
        for i, (table, nominal) in enumerate(zip(q, expected)):
            g = (
                table[np.abs(table.mid - k * CLOCK - nominal) < 100]
                .nlargest(1, "snr")
                .iloc[0]
            )
            selected.append(
                {
                    "family": group,
                    "visit": i + 1,
                    "multiplier": k,
                    "row": int(g.row),
                    "start_hz": int(g.freq),
                    "rate_hz_s": g.drift,
                    "mid_hz": g.mid,
                    "snr": g.snr,
                    "tick_hz": g.mid / k,
                    "tick_rate_hz_s": g.drift / k,
                }
            )
    return pd.DataFrame(selected)


def generate(table):
    rows = []

    def add(name, kind, f, v, s=1):
        ids = [block(x) for x in f]
        assert len(set(ids)) == 1 and ids[0] != block(F[0])
        for i in range(3):
            rows.append(
                {
                    "name": name,
                    "kind": kind,
                    "block": ids[i],
                    "visit": i + 1,
                    "mid_hz": f[i],
                    "rate_hz_s": v[i],
                    "sigma_hz": s * SIGMA[i],
                }
            )

    for k in (-1, 1):
        add(f"coarse{k:+}", "digital", F + k * COARSE, V)
    add("reverse406", "digital", 812 * COARSE - F, -V)
    for k in (1, 2, 3):
        add(f"node+{k}", "digital", F + k * NODE, V)
    for k in (-2, -1, 1, 2):
        add(f"nominal{k:+}", "spacing", F + k * CLOCK, V)
    for group, tab in table.groupby("family"):
        tick = tab.tick_hz.to_numpy()
        dv = tab.tick_rate_hz_s.to_numpy()
        for k in (-2, -1, 1, 2):
            add(f"{group}{k:+}", "spacing", F + k * tick, V + k * dv)
        for k in range(114, 119):
            add(f"{group}x{k}", "sideband", 2 * k * tick - F, 2 * k * dv - V)
        for family, k in CONTROL:
            if family == group:
                add(f"control{group}{k}", "known", k * tick, k * dv)
    for a, b in [(6, 5), (5, 4), (4, 3), (3, 2)]:
        add(f"ratio{a}_{b}", "harmonic", F * a / b, V * a / b, a / b)
    df = pd.DataFrame(rows)
    assert df.block.nunique() == 17
    assert df[df.kind != "known"].name.nunique() == 41
    return df


if __name__ == "__main__":
    ref = references()
    pred = generate(ref)
    ref.to_csv(ROOT / "anchors.csv", index=False, float_format="%.10f")
    pred.to_csv(ROOT / "predictions.csv", index=False, float_format="%.10f")
    print(ref[["family", "start_hz", "rate_hz_s", "snr"]])
    print(pred[pred.visit == 1].groupby("block").name.agg(list))
