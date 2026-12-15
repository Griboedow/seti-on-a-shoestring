"""Independent absolute-cadence residuals, beam-arm coefficients and timing flags."""

import hashlib
from dataclasses import dataclass

import numpy as np
import pandas as pd

from archive import get_relay
from select_field import RELAY, ROOT, SOURCE, TARGET

CADENCE = 29.4244 / 1440
MASK = pd.read_csv(RELAY / "mask.csv")
FIELDS = {"PDC": "PDCSAP_FLUX", "SAP": "SAP_FLUX", "background": "SAP_BKG"}
TERMS = ["direct", "first", "second", "both"]
SIGNS = np.array([1.0, -1.0, -1.0, 1.0])
assert (
    hashlib.sha256(SOURCE.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    == "69594f7789b8c5eee6a68a24a012952f3fc65e899571ba08bd192c029cccf2eb"
)
COEFF = pd.read_csv(SOURCE).query("split=='late'").copy()
assert np.allclose(COEFF[TERMS] @ SIGNS, COEFF.contrast, atol=1.0e-12)
assert set(COEFF.episode) == set(range(1, 12))


def save(df, name):
    df.to_csv(ROOT / name, index=False, lineterminator="\n", float_format="%.11g")


def grid(raw, kic, cad):
    """Align the unmodified archive cadence numbers. Never bridge a missing flux."""
    n = len(cad)
    j = raw["CADENCENO"].astype(int) - cad[0]
    assert np.all(np.diff(j) > 0)
    sel = (j >= 0) & (j < n)
    d = {"cad": cad}
    for k, v in raw.items():
        if k == "CADENCENO":
            continue
        a = np.full(n, np.nan)
        a[j[sel]] = v[sel]
        d[k] = a
    finite = (
        np.isfinite(d["TIME"])
        & np.isfinite(d["SAP_FLUX"])
        & np.isfinite(d["PDCSAP_FLUX"])
    )
    valid = finite & (d["SAP_QUALITY"] == 0)
    occult = np.zeros(n, dtype=bool)
    for p in MASK[MASK.kepid == kic].itertuples():
        phase = (
            np.remainder(d["TIME"] - p.koi_time0bk + p.koi_period * 0.5, p.koi_period)
            - p.koi_period * 0.5
        )
        occult |= np.abs(phase) <= p.koi_duration / 24 + CADENCE
    d.update(finite=finite, valid=valid, occult=occult, good=valid & ~occult)
    return d


def residual(d, field, good):
    y = np.where(good, d[FIELDS[field]], np.nan)
    denom = d["SAP_FLUX"] if field == "background" else d[FIELDS[field]]
    trend = pd.Series(y).rolling(49, center=True, min_periods=7).median().to_numpy()
    a = y - trend
    scale = 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a)))
    med = np.nanmedian(np.where(good, denom, np.nan))
    if (
        np.isfinite(y).sum() < 16
        or np.isfinite(a).sum() < 12
        or not np.isfinite(scale)
        or scale <= 0
        or not np.isfinite(med)
        or med <= 0
    ):
        a[:] = np.nan
        scale = med = np.nan
    return {
        "z": np.clip(a / scale, -5.0, 5.0),
        "ppm": a / med * 1.0e6,
        "scale": scale,
        "med": med,
        "trend": trend,
    }


def blocks(mask):
    edges = np.diff(np.r_[0, np.asarray(mask, dtype=int), 0])
    return list(zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)))


def tags(d):
    """Recovery ages count every long-cadence slot from the first resumed sample."""
    n = len(d["cad"])
    gap = ~d["finite"]
    quality = np.nan_to_num(d["SAP_QUALITY"]).astype(np.int64)
    long = np.zeros(n, dtype=bool)
    kind = np.full(n, "", object)
    age = np.full(n, -1, dtype=int)
    start = np.full(n, -1, dtype=int)
    short = np.full(n, -1, dtype=int)
    first = np.flatnonzero(~gap)[0]
    starts = [(first, "quarter")]
    records = []
    for a, b in blocks(gap):
        records.append(
            {
                "start": d["cad"][a],
                "end": d["cad"][b - 1],
                "length": b - a,
                "flags": int(np.bitwise_or.reduce(quality[a:b])),
                "resumes": b < n,
            }
        )
        if b - a >= 12:
            long[a:b] = True
            if a > 0 and b < n:
                starts.append((b, "long"))
    for j, k in starts:
        kind[j:] = k
        start[j:] = int(d["cad"][j])
        age[j:] = np.arange(n - j)
    for a, b in blocks(((quality & 32) > 0) & ~long):
        # If the flag is followed by a short gap, count from resumption.
        while b < n and gap[b] and not long[b]:
            b += 1
        if b < n and not long[b]:
            short[b:] = np.arange(n - b)
    return {"kind": kind, "age": age, "start": start, "short": short}, records


@dataclass
class Quarter:
    q: int
    cad: np.ndarray
    raw: dict
    weights: dict
    active: np.ndarray
    guard: np.ndarray
    times: dict
    gaps: list
    target: dict


def target_quarter(q):
    raw, _ = get_relay(TARGET, q)
    c = raw["CADENCENO"]
    cad = np.arange(int(c[0]), int(c[-1]) + 1)
    d = grid(raw, TARGET, cad)
    ep = COEFF.query("quarter==@q")
    assert np.max(np.abs(d["TIME"][ep.cadenceno - cad[0]] - ep.bkjd.values)) < 1e-8
    groups = {}
    for i, b in ep.groupby("episode"):
        w = np.zeros((4, len(cad)))
        for j, k in enumerate(TERMS):
            np.add.at(w[j], b.cadenceno.to_numpy() - cad[0], b[k].to_numpy())
        assert np.allclose(w.sum(axis=1), w[0].sum())
        assert abs((SIGNS @ w) @ np.nan_to_num(d["TIME"])) < 1e-7
        groups[int(i)] = w
    active = np.any(np.sum(list(groups.values()), axis=0) > 0, axis=0)
    guard = np.convolve(active.astype(int), np.ones(49), mode="same") > 0
    assert np.all(d["good"][active])
    t, g = tags(d)
    f = {field: residual(d, field, d["good"]) for field in FIELDS}
    return Quarter(q, cad, d, groups, active, guard, t, g, f)


def arms(w, f, minfrac=1.0):
    """Renormalize surviving samples only for individual incomplete comparison arms."""
    valid = np.isfinite(f)
    used = w @ valid.astype(float)
    nominal = w.sum(axis=1)
    frac = used / nominal
    ok = (frac >= minfrac - 1e-9) & (used > 0)
    a = np.divide(
        (w @ np.nan_to_num(f)) * nominal, used, out=np.full(4, np.nan), where=ok
    )
    return a, frac


def record(w, f, minfrac=1.0):
    a, frac = arms(w, f, minfrac)
    mass = w[0].sum()
    return dict(zip(TERMS, a)) | {
        "weight": mass,
        "contrast": a @ SIGNS,
        "mean_direct": a[0] / mass,
        "mean_contrast": a @ SIGNS / mass,
        "coverage": frac.min(),
        "complete": bool(frac.min() > 1.0 - 1.0e-9),
    }


def audit(quarters):
    gaps = []
    episodes = []
    stamps = []
    for q in quarters:
        gaps.extend(dict(quarter=q.q, **v) for v in q.gaps)
        for ep, w in q.weights.items():
            for field, z in q.target.items():
                a = record(w, z["z"])
                b = record(w, z["ppm"])
                episodes.append(
                    dict(
                        quarter=q.q,
                        episode=ep,
                        field=field,
                        scale_ppm=z["scale"] / z["med"] * 1.0e6,
                        **a,
                        direct_ppm=b["mean_direct"],
                        contrast_ppm=b["mean_contrast"],
                    )
                )
            for j, term in enumerate(TERMS):
                for left, right in blocks(w[j] > 0):
                    x = q.cad[left:right]
                    near = np.arange(max(0, left - 24), min(len(q.cad), right + 24))
                    flags = q.raw["SAP_QUALITY"][near]
                    valid = q.raw["good"][near]
                    time = q.times
                    stamps.append(
                        {
                            "quarter": q.q,
                            "episode": ep,
                            "arm": term,
                            "first": x[0],
                            "last": x[-1],
                            "weight": w[j, left:right].sum(),
                            "last_start": time["start"][left],
                            "kind": time["kind"][left],
                            "since_start": time["age"][left],
                            "since_desat": time["short"][left],
                            "finite": int(q.raw["finite"][near].sum()),
                            "flagged": int(((flags != 0) & np.isfinite(flags)).sum()),
                            "transits": int(q.raw["occult"][near].sum()),
                            "good": int(valid.sum()),
                            "good_before": int(np.sum(valid & (near < left))),
                            "good_after": int(np.sum(valid & (near >= right))),
                            "flag_union": int(
                                np.bitwise_or.reduce(np.nan_to_num(flags).astype(int))
                            ),
                        }
                    )
    save(pd.DataFrame(gaps), "gaps.csv")
    df = pd.DataFrame(episodes)
    save(df, "target.csv")
    save(pd.DataFrame(stamps), "timing.csv")
    return df


if __name__ == "__main__":
    qs = [target_quarter(q) for q in range(9, 17)]
    d = audit(qs)
    print(d.groupby("field")[TERMS + ["contrast"]].sum())
    print(d[d.field == "PDC"].round(3).to_string(index=False))
