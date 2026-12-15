"""Exploratory full-band relationships in the thresholded 2017 detections."""

from math import gcd

import numpy as np
import pandas as pd

from predict import ROOT, F, V, hits

MIN_DRIFT = 0.04
MIN_SCALE = 0.06
MAX_SCALE = 2.0
TOL_V = 0.25
TOL_FREQ = 70.0


def catalog_triples(tables, source, velocity):
    """Exhaustively choose both endpoint lines before testing the middle."""
    data = [
        t.loc[abs(t.drift) > MIN_DRIFT, ["mid", "drift", "snr", "row"]].to_numpy()
        for t in tables
    ]
    x, y, z = data
    rows = []
    span = MAX_SCALE * abs(source[2] - source[0])
    for a in x:
        for c in z[
            np.searchsorted(z[:, 0], a[0] - span) : np.searchsorted(
                z[:, 0], a[0] + span, side="right"
            )
        ]:
            scale = (c[0] - a[0]) / (source[2] - source[0])
            if not (MIN_SCALE <= abs(scale) <= MAX_SCALE):
                continue
            if (
                max(abs(a[1] - scale * velocity[0]), abs(c[1] - scale * velocity[2]))
                > TOL_V
            ):
                continue
            pos = a[0] + scale * (source[1] - source[0])
            for b in y[
                np.searchsorted(y[:, 0], pos - TOL_FREQ) : np.searchsorted(
                    y[:, 0], pos + TOL_FREQ, side="right"
                )
            ]:
                if (
                    abs(b[1] - scale * velocity[1]) > TOL_V
                    or b[1] * a[1] <= 0
                    or a[1] * c[1] <= 0
                ):
                    continue
                q = np.array([a, b, c])
                residual = q[:, 1] - scale * velocity
                delta = b[0] - pos
                metric = np.hypot(
                    abs(delta) / 30, np.linalg.norm(residual / [0.08, 0.055, 0.14])
                )
                result = {
                    "scale": scale,
                    "delta2": delta,
                    "max_velocity_error": max(abs(residual)),
                    "distance": metric,
                }
                for i, (f, d, s, r) in enumerate(q):
                    result.update(
                        {
                            f"row{i + 1}": int(r),
                            f"mid{i + 1}": f,
                            f"v{i + 1}": d,
                            f"snr{i + 1}": s,
                        }
                    )
                rows.append(result)
    return pd.DataFrame(rows).sort_values("distance")


def eligible(tab, a, b, n, target, velocity):
    """Consider every ordered hit pair satisfying the tolerances, not just its closest frequency."""
    f = tab.mid.to_numpy()
    d = tab.drift.to_numpy()
    estimates = (n * target - a * f) / b
    lo = np.searchsorted(f, estimates - 150 * n / abs(b))
    hi = np.searchsorted(f, estimates + 150 * n / abs(b), side="right")
    m = hi - lo
    i = np.repeat(np.arange(len(f)), m)
    j = np.repeat(lo - np.cumsum(m) + m, m) + np.arange(m.sum())
    residual = (a * f[i] + b * f[j]) / n - target
    dd = (a * d[i] + b * d[j]) / n - velocity
    good = (i != j) & (abs(dd) <= 0.3) & (abs(residual) <= 150)
    if a == b:
        good &= i < j
    return np.stack((f[i], f[j], d[i], d[j], residual, dd), axis=1)[good]


def combination(tables):
    rows = []
    sequences = []
    for a in range(1, 6):
        for b in range(-a, a + 1):
            if b == 0:
                continue
            for n in range(1, 6):
                if gcd(gcd(a, b), n) > 1:
                    continue
                sets = [eligible(t, a, b, n, x, y) for t, x, y in zip(tables, F, V)]
                # Require the two components to remain identifiable across all visits.
                complete = 0
                for first in sets[0]:
                    matches = [
                        q[np.all(abs(q[:, :2] - first[:2]) <= 3000, axis=1)]
                        for q in sets[1:]
                    ]
                    if any(len(m) == 0 for m in matches):
                        continue
                    for second in matches[0]:
                        for last in matches[1]:
                            complete += 1
                            seq = np.array([first, second, last])
                            result = {
                                "a": a,
                                "b": b,
                                "n": n,
                                "max_hz": max(abs(seq[:, 4])),
                                "max_rate": max(abs(seq[:, 5])),
                            }
                            for j, line in enumerate(seq):
                                result.update(
                                    {
                                        f"{label}_{j + 1}": value
                                        for label, value in zip(
                                            (
                                                "first",
                                                "second",
                                                "vfirst",
                                                "vsecond",
                                                "df",
                                                "dv",
                                            ),
                                            line,
                                        )
                                    }
                                )
                            sequences.append(result)
                rows.append(
                    {
                        "a": a,
                        "b": b,
                        "n": n,
                        "pairs1": len(sets[0]),
                        "pairs2": len(sets[1]),
                        "pairs3": len(sets[2]),
                        "triples": complete,
                    }
                )
    return pd.DataFrame(rows), pd.DataFrame(sequences)


def check_injection(tables):
    copies = []
    # Ensure no algorithmic hole at either drift sign or the search boundaries.
    for i, tab in enumerate(tables):
        inject = []
        for j, scale in enumerate([-0.9, 0.41, 0.8, 1.0, 1.3]):
            inject.append(
                {
                    "mid": 1320345678.0 + j * 60000 + scale * (F[i] - F[0]),
                    "drift": scale * V[i],
                    "row": -j - 1,
                    "snr": 30.0,
                }
            )
        copies.append(pd.concat([tab, pd.DataFrame(inject)]).sort_values("mid"))
    p = catalog_triples(copies, F, V)
    assert len(p[(p.row1 < 0) & (p.row2 == p.row1) & (p.row3 == p.row1)]) == 5


def evidence(table, forecast):
    records = []
    for row in forecast.itertuples():
        t = table[row.visit - 1]
        cand = t.iloc[np.argmin(abs(t.mid.to_numpy() - row.mid_hz))]
        records.append(
            {
                "name": row.name,
                "kind": row.kind,
                "visit": row.visit,
                "row": int(cand.row),
                "nearest_hz": cand.mid,
                "delta_hz": cand.mid - row.mid_hz,
                "nearest_rate": cand.drift,
                "delta_rate": cand.drift - row.rate_hz_s,
                "snr": cand.snr,
            }
        )
    return pd.DataFrame(records)


def main():
    on = hits()[::2]
    ref = pd.read_csv(ROOT / "anchors.csv")
    check_injection(on)
    matches = catalog_triples(on, F, V)
    matches.to_csv(ROOT / "catalog_triples.csv", index=False, float_format="%.8f")
    print(
        "ON counts",
        [len(t) for t in on],
        "non-static",
        [sum(abs(t.drift) > MIN_DRIFT) for t in on],
    )
    print(
        "Triples",
        len(matches),
        "max scale",
        max(abs(matches.scale)),
        "scale>=0.4",
        sum(abs(matches.scale) >= 0.4),
    )
    print(matches[abs(matches.scale) >= 0.4].head(3).round(3).to_string(index=False))
    for group in ("A", "B", "C"):
        z = ref[ref.family == group]
        test = catalog_triples(on, z.mid_hz.to_numpy(), z.rate_hz_s.to_numpy())
        print(
            "Anchor positive control",
            group,
            "triples",
            len(test),
            "with max velocity error <0.1 and |scale|>0.4",
            sum((test.max_velocity_error < 0.1) & (abs(test.scale) > 0.4)),
        )
    mix, seq = combination(on)
    mix.to_csv(ROOT / "catalog_mixtures.csv", index=False)
    if len(seq):
        seq.to_csv(ROOT / "catalog_links.csv", index=False, float_format="%.8f")
    print("Mixture prescriptions", len(mix), "triples", len(seq))
    tests = evidence(on, pd.read_csv(ROOT / "predictions.csv"))
    tests.to_csv(ROOT / "catalog_near.csv", index=False, float_format="%.8f")
    print(
        tests[tests.kind == "known"][["name", "visit", "delta_hz", "delta_rate", "snr"]]
        .round(2)
        .to_string(index=False)
    )
    print("Other predictions within 100 Hz and 0.25 Hz/s of nearest hit")
    print(
        tests[
            (tests.kind != "known")
            & (abs(tests.delta_hz) <= 100)
            & (abs(tests.delta_rate) <= 0.25)
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
