"""Freeze the highest-scoring early link, then test the late K2 data."""
from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.fft import rfft, irfft

from geometry import DRAWS, LABELS, DT, windows
from orbit import photometry
from sources import CACHE

SIM = 19999
SEED = 237801
SEGMENTS = ["early", "late"]
BASELINE = 181
CLIP = 4.5
MIN_COVERAGE = 20.
MIN_DAYS = 5


def mad(x):
    return 1.4826 * np.nanmedian(abs(x - np.nanmedian(x)))


def smooth(x, mask, width=BASELINE):
    return pd.Series(np.where(mask, x, np.nan)).rolling(
        width, center=True, min_periods=width//4).median().to_numpy()


def residual(flux, valid, width=BASELINE, relative=True):
    reference = smooth(flux, valid, width)
    use = valid & np.isfinite(reference) & np.isfinite(flux)
    y = np.zeros(len(flux))
    y[use] = flux[use] - reference[use]
    if relative:
        y[use] = y[use] / reference[use] * 1e6
    sigma = mad(y[use])
    assert np.isfinite(sigma) and sigma > 0
    return y, use, sigma


def blocks(mask):
    ii = np.flatnonzero(mask)
    gap_idx = np.argmax(np.diff(ii))
    assert ii[gap_idx+1]-ii[gap_idx] > 4/DT
    limits = [(0, int(ii[gap_idx])+1), (int(ii[gap_idx+1]), len(mask))]
    # Equal-length blocks to within one sample, each roughly one day long.
    return [[slice(chunk[0], chunk[-1]+1) for chunk in
             np.array_split(np.arange(a, b), round((b-a)*DT))] for a, b in limits]


def prepare(channel="PDCSAP_FLUX", width=BASELINE):
    q = photometry()
    with np.load(CACHE / "geometry.npz") as g:
        t, safe = g["t"], g["safe"]
    base = (q["SAP_QUALITY"] == 0) & np.isfinite(q["PDCSAP_FLUX"]) & np.isfinite(q["time"])
    parts = blocks(base)
    clean = base & safe & np.isfinite(q[channel])
    raw, use, sigma = residual(q[channel], clean, width, channel in ("PDCSAP_FLUX", "SAP_FLUX"))
    return t, raw, use, sigma, parts


def get_weights(key="main"):
    with np.load(CACHE / "geometry.npz") as d:
        return d[key].astype(float) / DRAWS


def centered(y, mask, pieces):
    yy = np.zeros(len(y))
    for sl in pieces:
        good = mask[sl]
        if good.any():
            yy[sl] = (y[sl] - np.mean(y[sl][good])) * good
    return yy


def pvalue(null, observed):
    return (1 + np.sum(null >= observed - 1e-10, axis=0)) / (len(null) + 1.)


def statistic(num, den):
    return np.divide(num, np.sqrt(np.maximum(den, 0.)), out=np.zeros_like(num), where=den > 1e-7)


def support(weight, mask, pieces):
    daily = np.stack([(weight[:, sl] ** 2) @ mask[sl] for sl in pieces])
    return daily.sum(axis=0), (daily >= 1.).sum(axis=0)


def distribution(weight, y, mask, pieces, seed, n=SIM):
    # Shift flux and availability together within each block. Use one
    # common shift per block for all 42 directions. FFT correlations evaluate
    # every possible integer shift, preserving the local sequences.
    rng = np.random.default_rng(seed)
    y = centered(y, mask, pieces)
    num = np.zeros((n, len(weight)))
    den = np.zeros_like(num)
    observed = np.zeros(len(weight))
    total = np.zeros_like(observed)
    for sl in pieces:
        w = weight[:, sl]
        v = mask[sl].astype(float)
        f = y[sl]
        m = len(f)
        active = np.where(np.max(w, axis=1) > 0.)[0]
        if not len(active):
            continue
        w = w[active]
        signal = irfft(rfft(w, axis=1) * rfft(f).conj(), n=m, axis=1)
        norm = irfft(rfft(w*w, axis=1) * rfft(v).conj(), n=m, axis=1)
        observed[active] += signal[:, 0]
        total[active] += norm[:, 0]
        shifts = rng.integers(m, size=n)
        num[:, active] += signal[:, shifts].T
        den[:, active] += norm[:, shifts].T
    null = statistic(num, den)
    actual = statistic(observed, total)
    sd = np.maximum(np.std(null, axis=0), 1e-9)
    avg = np.mean(null, axis=0)
    return dict(raw=actual, total=total, dot=observed, mean=avg, sd=sd,
                z=(actual - avg)/sd, null=(null-avg)/sd)


def eligible(weight, mask, parts):
    split = [support(weight, mask, p) for p in parts]
    return np.logical_and.reduce([(n >= MIN_COVERAGE) & (days >= MIN_DAYS) for n, days in split])


def full_range(pieces):
    return slice(pieces[0].start, pieces[-1].stop)


def summarize(t, weight, y, mask, pieces, dist, eligible_mask, name):
    block = full_range(pieces)
    w = weight[:, block]
    valid = mask[block]
    denom, days = support(weight, mask, pieces)
    np.testing.assert_allclose(denom, dist["total"], atol=1e-7)
    total = w @ valid
    out = []
    maxnull = dist["null"][:, eligible_mask].max(axis=1)
    for i, label in enumerate(LABELS):
        groups = windows((w[i] >= .1) & valid)
        score = dist["z"][i]
        out.append(dict(segment=name, direction=label, eligible=bool(eligible_mask[i]),
                        windows=len(groups), days=int(days[i]), weighted_minutes=total[i]*DT*1440,
                        squared_cadences=denom[i], z=score,
                        mean_ppm=dist["dot"][i]/total[i] if total[i] else np.nan,
                        coefficient_ppm=dist["dot"][i]/denom[i] if denom[i] else np.nan,
                        p=float(pvalue(dist["null"][:, i], score)),
                        p_max=float(pvalue(maxnull, score)) if eligible_mask[i] else None))
    return pd.DataFrame(out)


def main():
    t, raw, mask, sigma, parts = prepare()
    y = np.clip(raw, -CLIP*sigma, CLIP*sigma)
    weights = get_weights()
    good = eligible(weights, mask, parts)
    print("Eligible", int(good.sum()), "of", len(good), "scatter ppm", round(sigma, 2), flush=True)
    records, scans = [], []
    for h, segment in enumerate(SEGMENTS):
        group = parts[h]
        d = distribution(weights, y, mask, group, SEED+h)
        frame = summarize(t, weights, y, mask, group, d, good, segment)
        if h == 0:
            winner = int(np.argmax(np.where(good, d["z"], -np.inf)))
            frame.sort_values("z", ascending=False).to_csv("selection.csv", index=False, float_format="%.10g")
            Path("chosen.txt").write_text(LABELS[winner]+"\n")
        records.append(frame)
        print(frame.loc[good].nlargest(5, "z").round(4).to_string(index=False), flush=True)
        scans.append(d)
        np.savez_compressed(CACHE / (segment + "_null.npz"), **d)
    combined = pd.concat(records)
    combined.to_csv("scores.csv", index=False, float_format="%.10g")
    joint = np.minimum(scans[0]["z"], scans[1]["z"])
    null = np.minimum(scans[0]["null"], scans[1]["null"])
    maxnull = null[:, good].max(axis=1)
    pooled = pd.DataFrame(dict(direction=LABELS, eligible=good,
                               z_early=scans[0]["z"], z_late=scans[1]["z"], weaker=joint,
                               p_both=pvalue(null, joint),
                               p_all=[pvalue(maxnull, v) if use else np.nan for use, v in zip(good, joint)]))
    pooled.sort_values("weaker", ascending=False).to_csv("joint.csv", index=False, float_format="%.10g")
    pd.DataFrame({"strongest_minimum_z": maxnull}).to_csv("joint_null.csv.gz", index=False,
        float_format="%.9g", compression={"method": "gzip", "mtime": 0})
    b = int(np.argmax(np.where(good, joint, -np.inf)))
    print("Chosen link", LABELS[winner], round(float(records[1].iloc[winner].p), 5))
    print("Exploratory", pooled.iloc[b].to_dict())
    meta = dict(quality_and_star_masked=int(mask.sum()), scatter_ppm=sigma,
                early_days=len(parts[0]), late_days=len(parts[1]), eligible=int(good.sum()),
                selected=LABELS[winner], selected_early_z=scans[0]["z"][winner],
                held_z=scans[1]["z"][winner], held_p=float(records[1].iloc[winner].p),
                joint_best=LABELS[b], joint_p=pooled.iloc[b].p_all)
    for h, segment in enumerate(SEGMENTS):
        sl = full_range(parts[h])
        meta[segment] = dict(start=t[sl.start], stop=t[sl.stop-1], clean=int(mask[sl].sum()),
                             visible_minutes=float((weights[:, sl] @ mask[sl]).sum()*DT*1440))
    Path("summary.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
