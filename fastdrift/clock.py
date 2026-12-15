"""Derive the MLc2 clock from the public 2017 hit list outside the local band."""

import sys

import numpy as np
import pandas as pd
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import minimize

from copies import TRACKS, project, whiten
from fetch import ROOT, SCR, metadata, panel

sys.path.insert(0, str(ROOT.parent / "ridges"))
from read_archive import read

F0 = 33177600.0
H = 48751
CROSS = pd.read_csv(ROOT.parent / "ridges" / "crosscheck.csv")
SCANS = pd.read_csv(ROOT.parent / "network" / "scans.csv")


def get_subset():
    cache = SCR / "occurrences.npz"
    if not cache.is_file():
        chunks = []
        for q in sorted((ROOT.parent / "network" / "reduced").glob("*.npz")):
            with np.load(q) as ar:
                f = ar["freq"]
                keep = (
                    (abs(f - 1188537796) < 220000)
                    | (abs(f - 1347834353) < 220000)
                    | (abs(f - 1360275902) < 70000)
                    | (
                        (abs(f / F0 - np.rint(f / F0)) < 0.0009)
                        & (abs(ar["drift"]) > 0.04)
                    )
                )
                j = int(ar["start"]) + np.flatnonzero(keep)
                ix = np.searchsorted(SCANS.stop.to_numpy(), j, side="right")
                chunks.append(
                    pd.DataFrame(
                        {
                            "scan": ix,
                            "row": j,
                            "freq": f[keep],
                            "drift": ar["drift"][keep],
                            "snr": ar["snr"][keep],
                        }
                    )
                )
        if not chunks:
            raise FileNotFoundError(
                "Rebuild network/reduced first. See network/findings.md."
            )
        data = pd.concat(chunks, ignore_index=True)
        np.savez_compressed(cache, **{k: data[k].to_numpy() for k in data})
    with np.load(cache) as data:
        return pd.DataFrame(dict(data))


def clocks(hits):
    d = hits.copy()
    d["harm"] = np.rint(d.freq / F0).astype(int)
    d["step"] = d.freq / d.harm / 1200
    d["step_rate"] = d.drift / d.harm / 1200
    distant = ~d.freq.between(1340e6, 1370e6)
    d = d[(abs(d.freq - F0 * d.harm) < 14000) & distant & (abs(d.drift) > 0.04)]
    # Densest group to within +/- 10 Hz at the MLc2 frequency, one vote per harmonic.
    summaries = []
    retained = []
    for scan, q in d.groupby("scan"):
        if q.harm.nunique() < 5:
            continue
        steps = q.step.to_numpy()
        neighbors = [
            np.unique(q.harm.to_numpy()[abs(steps - v) < 10 / H]).size for v in steps
        ]
        if max(neighbors) < 5:
            continue
        seed = steps[np.argmax(neighbors)]
        g = (
            q[abs(q.step - seed) < 10 / H]
            .sort_values("snr", ascending=False)
            .drop_duplicates("harm")
            .copy()
        )
        step = g.step.median()
        rate = g.step_rate.median()
        target = SCANS.iloc[scan]
        summaries.append(
            {
                "scan": scan,
                "source": target["name"],
                "run": target.run,
                "mjd": target.mjd,
                "n": g.harm.nunique(),
                "step": step,
                "step_rate": rate,
                "scatter_hz": H * np.median(abs(g.step - step)),
                "drift_scatter_hz_s": H * np.median(abs(g.step_rate - rate)),
            }
        )
        if scan in range(2223, 2229):
            retained.append(
                g.assign(
                    delta_hz=(g.step - step) * H, delta_rate=(g.step_rate - rate) * H
                )
            )
    out = pd.DataFrame(summaries)
    out.to_csv(ROOT / "clock_census.csv", index=False, float_format="%.12g")
    pd.concat(retained).to_csv(
        ROOT / "clock_witnesses.csv", index=False, float_format="%.12g"
    )
    return out


def draw_track(f, z, track, rate, dt, radius):
    dz = np.median(np.diff(f))
    center = (track - f[0]) / dz
    sigma = np.hypot(0.85, rate * dt / dz / np.sqrt(12))
    k = np.rint(center).astype(int)[:, None] + np.arange(-radius, radius + 1)
    assert min(k.ravel()) >= 0 and max(k.ravel()) < len(f)
    start = k.min()
    stop = k.max() + 1
    shifts, scores = project(z[:, start:stop], center - start, sigma)
    a = np.flatnonzero(shifts == 0)[0]
    return (
        {
            "score": scores[a],
            "n_shifts": len(scores),
            "n_at_least": int((scores >= scores[a]).sum()),
            "max_offset_hz": shifts[np.argmax(scores)] * dz,
            "peak_score": scores.max(),
        },
        shifts,
        scores,
    )


def fit_triplet(f, z, track, rate, dt):
    # Diagnostic peak fitting only after the fixed-frequency test.
    dz = np.median(np.diff(f))
    chan = (track - f[0]) / dz
    bins = np.rint(chan).astype(int)[:, None] + np.arange(-13, 14)
    measured = np.take_along_axis(z, bins, axis=1)

    def score(p, values=False):
        shifts = p[0] + p[1] * (np.arange(16) - 7.5) / 7.5
        mu = chan + (shifts / dz)
        w = np.exp(-0.5 * ((bins - mu[:, None]) / p[2]) ** 2)
        w /= np.linalg.norm(w, axis=1, keepdims=True)
        samples = np.sum(measured * w, axis=1)
        if values:
            return samples
        return -samples.mean()

    res = minimize(
        score, [0.0, 0.0, 1.3], bounds=[(-10.0, 10.0), (-10.0, 10.0), (0.7, 3.8)]
    )
    vals = score(res.x, True)
    return {
        "mid_offset_hz": res.x[0],
        "slope_offset_hz_s": res.x[1] / (dt * 7.5),
        "sigma_bins": res.x[2],
        "mean_row_score": vals.mean(),
        "positive_rows": int((vals > 0).sum()),
    }, vals


def mlc2(cl):
    x, _h = read()
    groups = CROSS[CROSS.candidate == "mlc2"].copy()
    v = cl.set_index("scan").loc[groups.other_scan.to_numpy()]
    curve = CubicHermiteSpline(groups.start_seconds.to_numpy(), v.step, v.step_rate)
    snips = []
    side = []
    triplet = []
    rhythm = []
    for r in groups.itertuples():
        a = v.loc[r.other_scan]
        t = (np.arange(16) + 0.5) * r.tsamp
        straight = a.step + t * a.step_rate
        # The last comparison lacks a later clock anchor.
        tick = curve(t + r.start_seconds) if r.scan < 5 else straight
        rate = H * a.step_rate
        f0 = r.mid_MHz * 1e6 + (np.arange(4096) - 2047) * r.channel_hz
        z = whiten(x["mlc2"][r.scan], block=4096)
        info = {
            "scan": r.scan,
            "source": r.source,
            "source_scan": r.other_scan,
            "n": int(a.n),
            "step_hz": a.step,
            "rate_hz_s": rate,
            "predicted_start_hz": H * a.step,
            "predicted_mid_hz": H * np.mean(straight),
        }
        for mode, model in [("linear", straight), ("hermite", tick)]:
            if mode == "hermite" and r.scan == 5:
                continue
            checks, _, _ = draw_track(f0, z, H * model, rate, r.tsamp, 1550)
            snips.append(dict(**info, model=mode, **checks))
        if r.scan not in (0, 2, 4):
            continue
        q = TRACKS[(TRACKS.candidate == "mlc2") & (TRACKS.scan == r.scan)].iloc[0]
        for s in snips[-2:]:
            s["start_error_hz"] = (
                q.center_MHz * 1e6 + q.offset - q.slope * r.tsamp * 8 - H * a.step
            )
            s["rate_error_hz_s"] = q.slope - rate
        rec = next(
            rec
            for rec in metadata()
            if rec["candidate"] == "mlc2" and rec["scan"] == r.scan
        )
        freq, power, _hdr = panel(rec)
        z = whiten(power)
        rows = {}
        for n in range(48725, 48776):
            # Piecewise cubic interpolation to unrelated harmonics only.
            model = n * tick
            ev, _shifts, scores = draw_track(
                freq, z, model, n * a.step_rate, r.tsamp, 1800
            )
            side.append(dict(scan=r.scan, order=n, offset_order=n - 48750, **ev))
            if n in [48749, 48750, 48751]:
                props, vals = fit_triplet(freq, z, model, n * a.step_rate, r.tsamp)
                triplet.append(dict(scan=r.scan, order=n, **props))
                rows[n] = vals
        for j in range(16):
            rhythm.append(
                {
                    "scan": r.scan,
                    "time_row": j,
                    "lower": rows[48749][j],
                    "central": rows[48750][j],
                    "upper": rows[48751][j],
                }
            )
    for name, data in [
        ("forecast", snips),
        ("sidebands", side),
        ("triplet", triplet),
        ("row_strength", rhythm),
    ]:
        pd.DataFrame(data).to_csv(
            ROOT / (name + ".csv"), index=False, float_format="%.10f"
        )
    print(pd.DataFrame(snips).round(4).to_string(index=False))
    scores = pd.DataFrame(side).pivot(index="order", columns="scan", values="score")
    print(scores.loc[48745:48755].round(2).to_string())
    print(pd.DataFrame(triplet).round(4).to_string(index=False))
    print(pd.DataFrame(rhythm).iloc[:, 2:].corr())


def main():
    hits = get_subset()
    centers = clocks(hits)
    print("clock census", len(centers), centers.run.nunique(), centers.source.nunique())
    print(centers[centers.scan.between(2223, 2228)].to_string(index=False))
    mlc2(centers)


if __name__ == "__main__":
    main()
