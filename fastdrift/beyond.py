"""Predetermined predictions in the nearest scans outside the selected cadence."""

import numpy as np
import pandas as pd

from copies import ROOT, TRACKS, project, whiten
from external import external_metadata, read_extra


def evaluate(rec, broad=False):
    f, p, h = read_extra(rec)
    dt = h["tsamp"]
    dz = np.median(np.diff(f))
    t = rec["elapsed"] + (np.arange(16) + 0.5) * dt
    a = TRACKS[TRACKS.candidate == "mlc1"]
    if broad:
        profiles = pd.read_csv(ROOT / "profiles.csv").query("candidate=='mlc1'")
        a = a.copy()
        a["slope"] = profiles.slope.values
        a["offset"] = profiles.offset_hz.values
    rate, inter = np.polyfit(a.mid, a.offset, 1)
    f0 = a.center_MHz.iloc[0] * 1e6
    near = a.iloc[0 if rec["elapsed"] < 0 else -1]
    ref = f0 + inter + rate * t.mean()
    w = whiten(p)
    # Restrict CPU and controls to a symmetric region around the predictions.
    use = abs(f - ref) < 305000
    f = f[use]
    w = w[:, use]
    steps = np.arange(-150, 151) * 2000
    out = []
    if broad:
        from scipy.ndimage import gaussian_filter1d

        from copies import robust

        smooth = gaussian_filter1d(w, 40 / dz, axis=1)

    def projection(mid, v):
        if broad:
            c = (mid + v * (t - t.mean()) - f[0]) / dz
            col = np.floor(c).astype(int)
            alpha = c - col
            valid = np.arange(80 - col.min(), len(f) - 81 - col.max())
            yr = np.zeros(len(valid))
            for j in range(len(t)):
                start = col[j] + valid[0]
                yr += (1 - alpha[j]) * smooth[j, start : start + len(valid)]
                yr += alpha[j] * smooth[j, start + 1 : start + 1 + len(valid)]
            return valid, robust(yr)
        sigma = 1.55 * np.hypot(0.85, abs(v) * dt / dz / np.sqrt(12))
        return project(w, (mid + v * (t - t.mean()) - f[0]) / dz, sigma)

    for name, center, v in [
        ("global", ref, rate),
        ("tangent", f0 + near.offset + near.slope * (t.mean() - near.mid), near.slope),
    ]:
        shifts, z = projection(center, v)
        score = z[shifts == 0][0]
        out.append(
            {
                "source": rec["source"],
                "test": name,
                "mid_hz": center,
                "rate": v,
                "score": score,
                "n_controls_plus_target": len(z),
                "rank": int((z >= score).sum()),
            }
        )
    indices = np.rint(steps / dz).astype(int)[:, None] + np.arange(
        -int(900 / dz), int(900 / dz) + 1
    )
    vals = np.full(len(steps), -np.inf)
    best = np.zeros(len(steps))
    vel = np.zeros(len(steps))
    for v in np.arange(-72, -9) / 40:
        shifts, z = projection(ref, v)
        value = z[indices - shifts[0]]
        at = np.argmax(value, axis=1)
        m = value[np.arange(len(steps)), at]
        improve = m > vals
        vals[improve] = m[improve]
        best[improve] = indices[np.arange(len(steps)), at][improve] * dz
        vel[improve] = v
    i = len(steps) // 2
    out.append(
        {
            "source": rec["source"],
            "test": "local maximum",
            "mid_hz": ref + best[i],
            "rate": vel[i],
            "score": vals[i],
            "n_controls_plus_target": len(vals),
            "rank": int((vals >= vals[i]).sum()),
        }
    )
    controls = pd.DataFrame(
        {
            "source": rec["source"],
            "translation": steps,
            "peak": vals,
            "rate": vel,
            "offset_hz": best,
        }
    )
    return out, controls


if __name__ == "__main__":
    results = []
    control = []
    for rec in external_metadata():
        rows, ctrl = evaluate(rec)
        results += rows
        control.append(ctrl)
        print(pd.DataFrame(rows).to_string(index=False), flush=True)
    pd.DataFrame(results).to_csv(
        ROOT / "extra_tests.csv", index=False, float_format="%.8f"
    )
    pd.concat(control).to_csv(
        ROOT / "extra_controls.csv", index=False, float_format="%.7f"
    )
