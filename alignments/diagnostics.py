"""Repeat the alignment search under alternate geometry and photometry controls."""
import numpy as np
import pandas as pd

from geometry import LABELS, DT
from orbit import photometry, elements
from search import (prepare, get_weights, eligible, distribution, full_range, centered,
                    CLIP, SEED, SEGMENTS, pvalue, support, statistic)
from sources import CACHE

REPS = 4999


def detrend_phase(t, y, mask, parts):
    q = photometry()
    normalized = np.zeros(len(y))
    # Fit a broad orbital and roll-related baseline within each campaign half.
    for piece in parts:
        sl = full_range(piece)
        idx = np.arange(len(t))[sl][mask[sl]]
        x, yroll = q["POS_CORR1"][idx], q["POS_CORR2"][idx]
        columns = [np.ones(len(idx)), x, yroll, x*x, yroll*yroll, x*yroll]
        for period in elements()[1:, 1]:
            for n in range(1, 5):
                angle = (2*np.pi*n/period) * (t[idx] - t[0])
                columns.extend([np.sin(angle), np.cos(angle)])
        design = np.stack(columns, axis=1)
        coeff = np.linalg.lstsq(design, y[idx], rcond=1e-10)[0]
        normalized[idx] = y[idx] - design @ coeff
    return normalized


def shifted_reference(t, y, valid, parts, weights):
    records = []
    for h, blocks in enumerate(parts):
        daily = centered(y, valid, blocks)
        sl = full_range(blocks)
        for offset in [-720, -360, -90, -45, 0, 45, 90, 360, 720]:
            n = int(np.rint(offset / (1440*DT)))
            idx = np.arange(sl.start, sl.stop)
            ix = idx + n
            keep = (ix>=sl.start) & (ix<sl.stop)
            ix = ix[keep]
            w = weights[:, idx[keep]]
            num = w @ daily[ix]
            den = (w*w) @ valid[ix]
            c = statistic(num, den)
            for i, label in enumerate(LABELS):
                records.append(dict(direction=label, segment=SEGMENTS[h], offset_minutes=offset,
                                    squared_cadences=den[i], raw_score=c[i]))
    pd.DataFrame(records).to_csv("time_controls.csv", index=False, float_format="%.9g")


def main():
    t, raw, mask, sigma, parts = prepare()
    y = np.clip(raw, -CLIP*sigma, CLIP*sigma)
    weights = get_weights()
    good = eligible(weights, mask, parts)
    shifted_reference(t, y, mask, parts, weights)
    with np.load(CACHE / "diagnostic_pixels.npz") as q:
        compact = np.clip(q["compact"], -CLIP*q["scatter"], CLIP*q["scatter"])
        sky = np.clip(q["sky"], -CLIP*q["sky_sigma"], CLIP*q["sky_sigma"])
        use, flare, sky_ok = q["usable"], q["flare"], q["sky_ok"]
    channels = [("PDC", y, mask), ("phase_and_roll", detrend_phase(t,y,mask,parts), mask),
                ("veto", y, mask & ~flare), ("compact", compact, use),
                ("compact_veto", compact, use & ~flare), ("edge_sky", sky, sky_ok)]
    for name in ["SAP_FLUX", "SAP_BKG", "MOM_CENTR1", "MOM_CENTR2"]:
        _, r, ok, scale, _ = prepare(channel=name)
        channels.append((name, np.clip(r, -CLIP*scale, CLIP*scale), ok))
    out, maxima = [], []
    def evaluate(key, signal, valid, w):
        current = eligible(w, valid, parts)
        for h, blocks in enumerate(parts):
            d = distribution(w, signal, valid, blocks, SEED+h, n=REPS)
            n, days = support(w, valid, blocks)
            maxnull = d["null"][:, good].max(axis=1)
            for j, label in enumerate(LABELS):
                out.append(dict(check=key, segment=SEGMENTS[h], direction=label,
                          originally_eligible=good[j], still_eligible=current[j],
                          days=days[j], squared_cadences=n[j], score=d["z"][j],
                          p=pvalue(d["null"][:, j], d["z"][j]),
                          p_max7=pvalue(maxnull, d["z"][j]) if good[j] else None))
            if key == "PDC":
                for group, subset in [("eligible", good), ("all_directions", np.ones(42,dtype=bool))]:
                    maximum = d["null"][:, subset].max(axis=1)
                    winner = int(np.argmax(np.where(subset, d["z"], -np.inf)))
                    maxima.append(dict(search=group, segment=SEGMENTS[h], direction=LABELS[winner],
                                       z=d["z"][winner], p_max=pvalue(maximum, d["z"][winner])))
    for label, signal, available in channels:
        evaluate(label, signal, available, weights)
    for mode in ["narrow", "wide", "blocked", "occult", "tilted", "flipped", "nominal"]:
        evaluate(mode, y, mask, get_weights(mode))
    df = pd.DataFrame(out)
    df.to_csv("diagnostics.csv", index=False, float_format="%.9g")
    pd.DataFrame(maxima).to_csv("alternate_maxima.csv", index=False, float_format="%.9g")
    print(df.query("direction == 'd>c'").pivot(index="check", columns="segment", values="score").round(3))
    print(df.loc[df.check.isin(["PDC","compact","compact_veto","edge_sky"]) &
                 (((df.direction=="b>c") & (df.segment=="late")) |
                  ((df.direction=="d>e") & (df.segment=="late")) |
                  ((df.direction=="d>b") & (df.segment=="early")))]
          .pivot(index="direction", columns="check", values="score").round(3))
    print(pd.DataFrame(maxima).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
