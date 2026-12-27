"""K2-only search. No access to ground photometry or its timing."""

import warnings

import numpy as np
import pandas as pd
from acquire import ROOT, SCR
from numpy.lib.stride_tricks import sliding_window_view
from prepare import QUARTER, START

WIDTHS = [8, 12, 20]
SIDE = 12


def load():
    all_stars = pd.read_csv(ROOT / "targets.csv")
    data = np.load(ROOT / "bins.npz")
    assert np.array_equal(data["epic"], all_stars.epic)
    keep = all_stars.eligible
    return all_stars[keep].reset_index(drop=True), data["curves"][keep].astype(float)


def median(v):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "All-NaN slice encountered")
        return np.nanmedian(v, axis=-1)


def views(a, width):
    block = sliding_window_view(a, width + 2 * SIDE, axis=-1)
    return block[:, :, :SIDE], block[:, :, SIDE:-SIDE], block[:, :, -SIDE:]


def grid(d, curves, width, sign=1):
    """Return all required fixed-window measurements in star × time order."""
    before, box, after = views(curves[:, 0], width)
    covered = (np.isfinite(before).sum(axis=-1) >= 9) & (np.isfinite(after).sum(axis=-1) >= 9)
    covered &= np.isfinite(box).sum(axis=-1) >= width * 3 // 4
    base = np.minimum(sign * median(before), sign * median(after)) * sign
    loss = sign * (1 - median(box) / base)
    halves = np.stack([median(box[:, :, : width // 2]), median(box[:, :, width // 2 :])])
    edge = np.min(sign * (1 - halves / base[None]), axis=0)
    # Minimum depth shared by at least 75% of all expected bins.
    ordered = np.sort(sign * box, axis=-1)
    persistent = sign - ordered[:, :, width * 3 // 4 - 1] / base
    b, inbox, a = views(curves[:, 1], width)
    pbase = np.minimum(sign * median(b), sign * median(a)) * sign
    corrected = sign * (1 - median(inbox) / pbase)
    large = (loss >= 0.02) & covered
    peers = covered.sum(axis=0)[None] - covered.astype(int)
    peers_hit = large.sum(axis=0)[None] - large.astype(int)
    veto = (peers >= 20) & (peers_hit * 20 >= peers)
    err = np.maximum(d.sap_scatter.to_numpy()[:, None], 0.002)
    return {
        "covered": covered,
        "loss": loss,
        "edge": edge,
        "persistent": persistent,
        "corrected": corrected,
        "peers": peers,
        "peers_hit": peers_hit,
        "veto": veto,
        "err": err,
    }


def passes(g, amplitude=0.0):
    """Exact change to in-window summaries when all in-window fluxes scale."""

    def drop(key):
        return amplitude + (1 - amplitude) * g[key]

    depth = drop("loss")
    shape = (
        (drop("edge") >= 0.5 * depth)
        & (drop("persistent") >= 0.5 * depth)
        & (drop("corrected") >= 0.4 * depth)
    )
    score = (depth >= 0.03) & (depth >= 5 * g["err"])
    return g["covered"] & ~g["veto"] & shape & score


def row(d, curves, g, i, j, w, sign):
    k = j + SIDE
    dx = []
    for col in [2, 3]:
        v = curves[i, col]
        nearby = np.r_[v[j:k], v[k + w : k + w + SIDE]]
        dx.append(float(median(v[k : k + w]) - median(nearby)))
    return {
        "epic": int(d.epic.iloc[i]),
        "sign": sign,
        "start": START + k * QUARTER,
        "days": w * QUARTER,
        "loss": g["loss"][i, j],
        "score": g["loss"][i, j] / g["err"][i, 0],
        "edge": g["edge"][i, j],
        "persistent": g["persistent"][i, j],
        "corrected": g["corrected"][i, j],
        "peers": g["peers"][i, j],
        "peers_hit": g["peers_hit"][i, j],
        "veto": g["veto"][i, j],
        "dx": dx[0],
        "dy": dx[1],
        "offset": np.hypot(*dx),
        "n_bins": np.isfinite(curves[i, 0, k : k + w]).sum(),
    }


def run():
    d, curves = load()
    all_pass, diagnostics, stats = [], [], []
    for sign in [1, -1]:
        for w in WIDTHS:
            g = grid(d, curves, w, sign)
            hit = passes(g)
            deep = g["covered"] & (g["loss"] >= 0.03) & (g["loss"] >= 5 * g["err"])
            shape = deep & (g["edge"] >= 0.5 * g["loss"]) & (g["persistent"] >= 0.5 * g["loss"])
            both = shape & (g["corrected"] >= 0.4 * g["loss"])
            stats.append(
                {
                    "sign": sign,
                    "days": w / 4,
                    "opportunities": hit.size,
                    "covered": g["covered"].sum(),
                    "deep": deep.sum(),
                    "persistent": shape.sum(),
                    "both": both.sum(),
                    "kept": hit.sum(),
                    "affected": hit.any(axis=1).sum(),
                    "peer_vetoed": (g["veto"] & g["covered"]).sum(),
                }
            )
            for i, j in zip(*np.nonzero(hit)):
                all_pass.append(row(d, curves, g, i, j, w, sign))
            # The deepest and closest-to-passing windows are diagnostic,
            # never inputs to the target or timing selection.
            depth = g["loss"]
            scales = [
                depth / 0.03,
                depth / (5 * g["err"]),
                g["edge"] * 2 / np.maximum(depth, 0.001),
                g["persistent"] * 2 / np.maximum(depth, 0.001),
                g["corrected"] / 0.4 / np.maximum(depth, 0.001),
            ]
            margin = np.minimum.reduce(scales)
            for tag, key in [("largest", depth), ("closest", margin)]:
                ok = g["covered"] & ~hit
                ordered = np.argsort(np.where(ok, key, -np.inf).ravel())[::-1]
                seen = set()
                for index in ordered:
                    i, j = np.unravel_index(index, depth.shape)
                    if i in seen:
                        continue
                    if not ok[i, j]:
                        break
                    seen.add(i)
                    diagnostics.append(
                        dict(reason=tag, margin=margin[i, j], **row(d, curves, g, i, j, w, sign))
                    )
                    if len(seen) == 5:
                        break
            if sign == 1:
                np.savez_compressed(SCR / f"grid{w}.npz", **g)
    stats = pd.DataFrame(stats)
    print(stats.to_string(index=False), flush=True)
    stats.to_csv(ROOT / "flow.csv", index=False)
    pd.DataFrame(diagnostics).to_csv(ROOT / "diagnostics.csv", index=False)
    best = []
    for key in sorted({(x["epic"], x["sign"]) for x in all_pass}):
        rows = [x for x in all_pass if (x["epic"], x["sign"]) == key]
        winner = max(rows, key=lambda a: a["score"])
        repeats = [
            v
            for v in rows
            if v["start"] >= winner["start"] + winner["days"]
            or v["start"] + v["days"] <= winner["start"]
        ]
        best.append(dict(**winner, boxes=len(rows), disjoint=len(repeats) > 0))
    columns = [k for k in diagnostics[0] if k not in ("reason", "margin")] + ["boxes", "disjoint"]
    output = pd.DataFrame(best, columns=columns)
    output.to_csv(ROOT / "nominations.csv", index=False)
    print(output.to_string(index=False)[:1800])


if __name__ == "__main__":
    run()
