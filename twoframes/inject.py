"""Inject one labelled hit pair per scan, with the original comparison lists."""
import numpy as np
import pandas as pd

from sky import ROOT, CACHE, scans
from screen import CH, STEP, VETO, archive, geometry, reference_values, nearest, options, assignments

SEED = 170903491
TRIALS = ("catalogue", "noise", "phase_1h", "phase_1d", "pointing", "position_1991",
          "inverse_first_order", "reverse_slopes")


def bandwidth(r):
    """Total width in nominal Hz giving geometric support for an exact pair."""
    split = 20_000 / abs(r.B-r.G)
    rate = .025 / max(abs(r.dB), abs(r.dG))
    result = 0.
    for lo, hi in [(1.10e9, 1.20e9), (1.35e9, 1.90e9)]:
        left = max(lo, lo/r.B, (lo+16000)/r.G, split, rate)
        right = min(hi, hi/r.B, (hi-16000)/r.G)
        result += max(0, right-left)
    return result


def measured(r, f0, mode, shift, noise, case):
    """Shared channel grid, separate slope estimates. Frequencies are rounded to Hz."""
    df, step = CH[mode], STEP[mode]
    b = f0*r.B
    g = f0*r.G
    slopes = np.array([r.dB, r.dG])*f0
    if case.startswith("phase"):
        lag = 3600 if case == "phase_1h" else 86400
        # Send the correction needed at the wrong reception time, with the
        # actual station and its associated B factor remaining on time.
        g = b / getattr(r, f"ratio{lag}")
        endpoint = f0 * (r.B+300*r.dB) / getattr(r, f"end{lag}")
        slopes[1] = (endpoint-g)/300
    if case == "pointing":
        g = b/r.ratio_pointing
    if case == "position_1991":
        g = b/r.ratio_old
    if case == "inverse_first_order":
        g = b*(1 - (r.B-r.G))
    if case == "reverse_slopes":
        slopes *= -1
    f = np.array([b, g])
    if case == "noise":
        f += noise[:2]*df
        slopes += noise[2:]*step
    measured_hz = np.rint(np.rint(f/df-shift)*df+shift*df)
    return measured_hz, np.rint(slopes/step)*step


def check(r, f, d, off, full=None):
    """The injection is the last two rows. Other hits cannot count as a recovery."""
    z = np.full(2, 35.)
    if full is not None:
        f, d, z = (np.concatenate((x, y)) for x, y in zip(full, (f, d, z)))
    _, a, b = options(r, f, d, z)
    i, j, _, k = assignments(r, f, a, b)
    found = np.any((i == len(f)-2) & (j == len(f)-1) & (k == 0))
    return found, found and (nearest(off, f[-2:]) > VETO).all()


def main():
    m, (a, refs) = scans(), geometry()
    arrays = archive(m)
    modes = pd.read_csv(CACHE / "counts.csv", index_col="scan")["mode"]
    rng = np.random.default_rng(SEED)
    rows = []
    for i, r in enumerate(a.itertuples()):
        off = reference_values(m, arrays[0], refs[r.Index])
        mode = modes.loc[r.Index]
        assert mode in [0, 1]
        pick = rng.uniform(0, 650e6)
        f0 = 1.1e9 + pick + 150e6*(pick >= 100e6)
        shift, noise = rng.random(), rng.normal(size=4)
        ideal_f = f0*np.array([r.B, r.G])
        ideal_d = f0*np.array([r.dB, r.dG])
        supported, _ = check(r, ideal_f, ideal_d, off)
        width = bandwidth(r)
        for case in TRIALS:
            f, d = measured(r, f0, mode, shift, noise, case)
            pre, post = check(r, f, d, off)
            if i % 23 == 0:
                # Check that isolated labelled trials and explicit insertions agree.
                full = [x[r.start:r.stop].astype(float) for x in arrays]
                assert (pre, post) == check(r, f, d, off, full)
            rows.append(dict(scan=r.Index, hip=r.hip, supported=supported, width=width,
                             case=case, f0=f0, before=pre, after=post,
                             residual=f[1]/r.G-f[0]/r.B))
    out = pd.DataFrame(rows)
    out.to_csv(CACHE/"injected.csv", index=False, lineterminator="\n", float_format="%.12g")
    one = out[out.case == "catalogue"]
    print("Nonempty geometry, scans and stars:", (one.width > 0).sum(), one[one.width > 0].hip.nunique())
    print("Mean in-band fraction:", one.width.mean()/650e6, "support:", one.supported.sum())
    stats = []
    for key, g in out.groupby("case", sort=False):
        trial = g[g.supported]
        stats.append(dict(case=key, scans=len(g), supported=len(trial), before=trial.before.sum(),
                          after=trial.after.sum(), total_recovered=g.after.sum(),
                          median_abs_hz=trial.residual.abs().median(),
                          p95_abs_hz=trial.residual.abs().quantile(.95)))
    table = pd.DataFrame(stats)
    print(table.to_string(index=False))
    table.to_csv(ROOT/"injections.csv", index=False, lineterminator="\n", float_format="%.8g")


if __name__ == "__main__":
    main()
