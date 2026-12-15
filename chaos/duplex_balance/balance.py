"""Fixed additive comparisons, guarded calibration and sensitivity diagnostics."""
import numpy as np
from scipy.signal import find_peaks
from extract import PANELS

TIME = np.array([300., 425.])[:, None] + .1 + .2*np.arange(375)
LAGS = np.arange(-240, 241) / 10
TEST = (0., -.2, .2, -18., 18.)
# Right observation, red input, black oscillator, allow a constant display shift.
PAIRS = {"local_Y": ("Y", "Rb", "U", False), "local_X": ("X", "Ra", "V", False),
         "command_B": ("B", "Rb", "V", True), "command_A": ("A", "Ra", "U", True)}


def sample(trace, t, nearest=False):
    x, y = trace
    if np.min(t) < x[0] or np.max(t) > x[-1]:
        raise ValueError("Extrapolation forbidden")
    if nearest:
        return y[np.searchsorted((x[1:]+x[:-1])/2, t)]
    return np.interp(t, x, y)


def rms(x):
    return float(np.sqrt(np.mean(x*x)))


def corr(x, y):
    x, y = x-x.mean(), y-y.mean()
    den = rms(x)*rms(y)
    return float((x*y).mean()/den) if den > 1e-20 else None


def relations(d):
    result = {key: (d[right], d[red]-d[black], offset)
              for key, (right, red, black, offset) in PAIRS.items()}
    ey, ex = d["Y"]-d["B"], d["X"]-d["A"]
    result.update(sum=(d["X"]+d["Y"], d["A"]+d["B"], True),
                  error_Y=(ey, d["V"]-d["U"], True),
                  error_X=(ex, d["U"]-d["V"], True),
                  opposed=(ex, -ey, True))
    return result


def compare(y, f, offset):
    shift = float(np.mean(y[0]-f[0])) if offset else 0.
    err = y[1]-f[1]-shift
    return dict(train_offset=shift, train_rms=rms(y[0]-f[0]-shift),
                test_corr=corr(y[1], f[1]), test_rms=rms(err),
                test_bias=float(err.mean()), max_absolute=float(abs(err).max()),
                target_sd=float(np.std(y[1])))


def fixed(traces, t=TIME, nearest=False):
    d = {k: sample(v, t, nearest) for k, v in traces.items()}
    out = {k: compare(*terms) for k, terms in relations(d).items()}
    e = np.stack([d["X"]-d["A"], d["Y"]-d["B"]])
    x, y = e[:, 1] - e[:, 0].mean(axis=-1, keepdims=True)
    total = rms(x+y)
    out["errors"] = dict(x_rms=rms(x), y_rms=rms(y), cross_product=float((x*y).mean()),
                         correlation=corr(x, y), sum_rms=total,
                         ratio=total/np.hypot(rms(x), rms(y)))
    out["passes"] = {key: out[key]["test_rms"] <= .015 and out[key]["test_corr"] >= .99
                     for key in PAIRS}
    out["passes"]["sum"] = bool(total <= .015)
    return out


def fit(y, predictors, offset, delta):
    # Rows 0 and 1 belong to time-disjoint calibration and evaluation windows.
    mat = np.stack([np.ones_like(y), *predictors], axis=-1)
    beta = np.linalg.lstsq(mat[0], y[0], rcond=None)[0]
    pred = mat @ beta
    out = dict(lag_ms=float(delta), coefficients=beta.tolist(),
               train_rms=rms(y[0]-pred[0]), test_rms=rms(y[1]-pred[1]),
               test_corr=corr(y[1], pred[1]))
    if len(predictors) == 1:
        raw = compare(y, predictors[0], offset)
        out.update(unit_gain_rms=raw["test_rms"], raw_corr=raw["test_corr"])
    return out


def delay(traces):
    normal = {k: sample(v, TIME) for k, v in traces.items()}
    reference = relations(normal)
    best, probes = {}, {}

    def record(name, row):
        def criterion(v):
            d = v["lag_ms"]
            return v["train_rms"], abs(d), d
        if name not in best or criterion(row) < criterion(best[name]):
            best[name] = row
        if row["lag_ms"] in TEST:
            probes.setdefault(name, []).append(row)

    for delta in LAGS:
        shifted = {k: sample(v, TIME+delta) for k, v in traces.items()}
        for name, (_, predictor, offset) in relations(shifted).items():
            record(name, fit(reference[name][0], [predictor], offset, delta))
        for name, (obs, red, black, offset) in PAIRS.items():
            r, b = shifted[red], normal[black]
            record(name+"_red_shift", fit(normal[obs], [r-b], offset, delta))
            record(name+"_free", fit(normal[obs], [r, b], offset, delta))
    return dict(best=best, probes=probes)


def pulse_centers(trace, fraction):
    grid = np.linspace(276., 524., 4961)
    y = sample(trace, grid)
    peaks = find_peaks(y, distance=120, prominence=.45*np.ptp(y))[0]
    level = np.min(y) + fraction*np.ptp(y)
    runs = np.diff(np.r_[False, y >= level, False].astype(int))
    def crossing(i):
        return grid[i-1]+(level-y[i-1])*(grid[i]-grid[i-1])/(y[i]-y[i-1])
    centers = []
    for lo, hi in zip(np.flatnonzero(runs == 1), np.flatnonzero(runs == -1), strict=True):
        if lo and hi < len(y) and np.any((peaks >= lo) & (peaks < hi)):
            centers.append((crossing(lo)+crossing(hi))/2)
    return np.array(centers)


def timing(trace):
    def describe(f):
        centers = pulse_centers(trace, f)
        spacing = np.diff(centers)
        slots = np.maximum(1, np.rint(spacing/12.5))
        index = np.r_[0, np.cumsum(slots)]
        step, origin = np.polyfit(index, centers, 1)
        nominal = centers-12.5*index
        return dict(n=len(centers), slot_span=int(index[-1]), min_spacing_ms=spacing.min(),
                    median_spacing_ms=np.median(spacing), max_spacing_ms=spacing.max(),
                    spacing_rms_vs_nominal_ms=rms(spacing-12.5*slots),
                    nominal_phase_rms_ms=float(nominal.std()), fitted_step_ms=step,
                    fitted_phase_rms_ms=rms(centers-step*index-origin))
    return {str(round(100*f)): describe(f) for f in (.4, .5, .6)}


def synthetic(traces, axes, quantized):
    # Interpolate source functions onto each display's own time grid before rounding.
    centers = {k: sample(traces[k], TIME[0]).mean() for k in ("A", "B")}
    out = {k: traces[k] for k in ("A", "B")}
    for name in ("U", "V", "Ra", "Rb", "Y", "X"):
        t = traces[name][0]
        t = t[(t > 275.5) & (t < 524.5)]
        u, v, a, b = [sample(traces[k], t) - centers.get(k, 0.) for k in ("U", "V", "A", "B")]
        y = dict(U=u, V=v, Ra=u+a, Rb=v+b, Y=v+b-u, X=u+a-v)[name]
        if quantized:
            def snap(values, key):
                axis = axes[PANELS[name]][key]
                step = .2*axis["gain"]
                return axis["zero"] + step*np.rint((values-axis["zero"])/step)
            t, y = snap(t, "time_ms"), snap(y, "level")
        if np.any(np.diff(t) <= 0):
            raise ValueError("Degenerate synthetic time grid")
        out[name] = np.stack((t, y))
    return fixed(out)
