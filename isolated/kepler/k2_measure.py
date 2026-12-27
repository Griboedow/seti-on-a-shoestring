"""Measure single-event candidates without consulting the second telescope."""

import sys

import numpy as np
import pandas as pd
from k2_archive import read
from sources import ROOT, SCR, save

HARD = sum([1, 2, 4, 8, 32, 256, 16384, 65536, 1048576, 1024, 128, 8192, 524288])
MASK = HARD | 2048
assert HARD == 1664431
CLASSES = np.array(["clean", "masked", "other"])
KNOWN = {212813907, 246191231, 245978988, 246251988}
MEASURED = SCR / "losses"
MEASURED.mkdir(exist_ok=True)


def classify(q):
    return np.where(q == 0, 0, np.where((q & MASK) > 0, 1, 2))


def mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def local(values, cad, reference):
    """Fixed 4..24 off-center samples, with gaps counted in cadence numbers."""
    offsets = np.r_[np.arange(-24, -3), np.arange(4, 25)]
    index = np.asarray(cad - cad[0] + 24, int)
    padded = np.full(index[-1] + 25, np.nan)
    padded[index[reference]] = values[reference]
    z = padded[index[:, None] + offsets]
    good = np.isfinite(z)
    n = good.sum(axis=1)
    keep = (n >= 10) & (good[:, :21].sum(axis=1) >= 3) & (good[:, 21:].sum(axis=1) >= 3)
    y = np.sort(z[keep], axis=1)
    row = np.arange(len(y))
    ans = np.full(len(cad), np.nan)
    ans[keep] = (y[row, n[keep] // 2] + y[row, (n[keep] - 1) // 2]) / 2
    return ans


def extract(epic, z):
    time_ok = np.isfinite(z["time"])
    q, cad, sap = z["quality"], z["cad"], z["sap"].astype(float)
    raw = time_ok & np.isfinite(sap)
    ref = raw & (q == 0)
    base = local(sap, cad, ref)
    valid = raw & (base > 0)
    loss = np.full(len(sap), np.nan)
    loss[valid] = 1 - sap[valid] / base[valid]
    oot = loss[ref & valid]
    s = max(mad(oot), 0.001)
    spread = np.nan
    if ref.any():
        lo, mid, hi = np.quantile(sap[ref], [0.05, 0.5, 0.95])
        if mid > 0:
            spread = (hi - lo) / mid
    quiet = len(oot) >= 120 and s <= 0.015 and spread <= 0.05
    hit = (loss >= 0.03) & (loss >= 7 * s)
    i = int(np.nanargmax(loss)) if valid.any() else 0
    repeats = hit & (np.abs(cad - cad[i]) > 4)
    group = classify(q)
    result = {
        "epic": epic,
        "rows": len(sap),
        "finite": int(raw.sum()),
        "valid": int(valid.sum()),
        "references": len(oot),
        "sigma": s,
        "spread": spread,
        "quiet": quiet,
        "listed": epic in KNOWN,
        "zero_pdc": int((z["pdc"] == 0).sum()),
        "positive_pdc": int((z["pdc"] > 0).sum()),
        "triggers": int(hit.sum()),
        "outside": int(repeats.sum()),
        "peak_cad": cad[i],
        "peak_time": z["time"][i],
        "peak": loss[i],
        "peak_q": q[i],
        "peak_group": CLASSES[group[i]],
        "first": int(cad[hit].min()) if hit.any() else -1,
        "last": int(cad[hit].max()) if hit.any() else -1,
    }
    for code, label in enumerate(CLASSES):
        m = group == code
        for what, mask in [("n", m), ("raw", m & raw), ("used", m & valid), ("hits", m & hit)]:
            result[f"{label}_{what}"] = int(np.count_nonzero(mask))
    return result, loss, base, hit


def events(epic, z, los, i, radius=4):
    """Keep enough context to inspect isolated events and the joint artifact."""
    local_rows = abs(z["cad"] - z["cad"][i]) <= radius
    ref = np.isfinite(z["time"]) & (z["quality"] == 0)
    d = pd.DataFrame(
        {
            "epic": epic,
            "cad": z["cad"],
            "time": z["time"],
            "q": z["quality"],
            "sap": z["sap"],
            "pdcsap": z["pdc"],
            "loss": los,
        }
    )
    for k in ["pdc", "x", "y"]:
        a = z[k].astype(float)
        usable = ref & np.isfinite(a)
        if k == "pdc":
            usable &= a != 0
        avg = local(a, z["cad"], usable)
        if k == "pdc":
            d["pdc_loss"] = 1 - np.divide(
                a, avg, out=np.full_like(avg, np.nan), where=(avg > 0) & (a != 0)
            )
        else:
            d["delta_" + k] = a - avg
    return d.loc[local_rows]


def study(arm, campaign):
    space = arm == "space"
    label = arm + str(campaign)
    if space:
        cat = pd.read_csv(ROOT / "overlap.csv")
    else:
        cat = pd.read_csv(ROOT / "stars.csv.gz")
        cat = cat[cat.campaign == campaign].assign(stellar=True)
    file = "overlap_files.csv" if space else "k2_files.csv.gz"
    paths = pd.read_csv(ROOT / file)
    assert paths.epic.is_unique
    selected = cat.merge(paths[["epic", "channel", "step", "error"]], on="epic", validate="1:1")
    assert len(selected) == len(cat)
    stars = []
    n, h = np.zeros((2, 200000), int)
    for target in selected.itertuples():
        if isinstance(target.error, str):
            continue
        epic = target.epic
        z = read(epic)
        row, loss, base, hit = extract(epic, z)
        keep = target.stellar and row["quiet"]
        row.update(eligible=target.stellar, selected=keep, channel=target.channel, step=target.step)
        stars.append(row)
        if not keep:
            continue
        cad = z["cad"]
        valid = np.isfinite(loss)
        n[cad] += valid
        h[cad] += hit
        np.savez_compressed(MEASURED / f"{epic}.npz", loss=loss, base=base)
    d = pd.DataFrame(stars)
    idx = d.peak_cad.to_numpy()
    d["peers"] = n[idx] - (d.selected & d.peak.notna()).astype(int)
    d["peer_hits"] = h[idx] - (d.selected & (d.triggers > 0)).astype(int)
    d["coincident"] = (d.peers >= 20) & (20 * d.peer_hits >= d.peers)
    d["isolated"] = d.selected & (d.triggers > 0) & (d.outside == 0)
    d["test"] = d.isolated & ~d.coincident
    save(d, label + "_stars.csv.gz")
    active = np.flatnonzero(n)
    save(pd.DataFrame({"cad": active, "n": n[active], "hits": h[active]}), label + "_cadences.csv")
    print(
        label,
        "stars",
        len(d),
        "eligible",
        d.eligible.sum(),
        "quiet",
        d.quiet.sum(),
        "selected",
        d.selected.sum(),
        "trigger",
        (d.selected & (d.triggers > 0)).sum(),
        "isolated",
        d.isolated.sum(),
        "pass",
        d.test.sum(),
    )
    print(d[d.selected].groupby("peak_group")[["isolated", "coincident", "test"]].sum())
    for name in CLASSES:
        print(
            name,
            d.loc[d.selected, [name + "_" + x for x in ["n", "raw", "used", "hits"]]]
            .sum()
            .tolist(),
        )


if __name__ == "__main__":
    study("space", 19)
    if "space" not in sys.argv:
        for c in [17, 19]:
            study("ground", c)
