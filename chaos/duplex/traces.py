"""Read Wagemakers et al. Figure 5. All PDF and vertex data stay local."""
import argparse
import hashlib
import io
import json
from pathlib import Path
from statistics import linear_regression

import numpy as np

HERE = Path(__file__).resolve().parent
SCRATCH = HERE / "scratch"
PDF = SCRATCH / "wagemakers.pdf"
CACHE = SCRATCH / "figure5.npz"
SUMMARY = HERE / "extraction.json"
URL = "https://burjcdigital.urjc.es/server/api/core/bitstreams/65e8d739-543f-44de-883b-ad5d55a648e3/content"
PDF_SHA = "8aaa542afeb52f2797fe19c063a7f9403c23ce924d8134fc453e26b3765bd558"
COLORS = {(0, 0, 0): "black", (0, 0, 1): "blue", (1, 0, 0): "red"}
KEYS = {("top", "black"): "ma", ("middle", "black"): "mb",
        ("top", "blue"): "blue", ("middle", "red"): "red",
        ("bottom", "blue"): "blue_copy", ("bottom", "red"): "red_copy",
        ("bottom", "black"): "difference"}


def source(fetch):
    """No network unless requested. Never replace a different local source."""
    if fetch and not PDF.exists():
        import requests
        response = requests.get(URL, timeout=(15, 60))
        response.raise_for_status()
        data = response.content
    else:
        data = PDF.read_bytes()
    if hashlib.sha256(data).hexdigest() != PDF_SHA:
        raise ValueError("Unexpected manuscript SHA-256")
    if not PDF.exists():
        SCRATCH.mkdir(exist_ok=True)
        PDF.write_bytes(data)
    return data


def paths(data):
    """Yield strokes after the Figure 5 background, in tenths of a point."""
    from pypdf import PdfReader
    ops = PdfReader(io.BytesIO(data)).pages[3].get_contents().operations
    color, scale, stack = (0, 0, 0), 1.0, []
    inside = False
    for args, op in ops:
        if op == b"q":
            stack.append((color, scale))
        elif op == b"Q":
            color, scale = stack.pop()
        elif op == b"cm":
            a, b, c, d, x, y = map(float, args)
            scale = scale * a if a == d and b == c == x == y == 0 else None
        elif op == b"RG":
            color = tuple(map(float, args))
        elif op == b"G":
            color = (float(args[0]),) * 3
        elif op == b"re" and tuple(map(float, args)) == (3164, 3655.32, 2667.82, 2061.52):
            inside = True
        elif inside and op == b"m":
            if scale != 0.1:
                raise ValueError("Unexpected drawing transformation")
            points = [tuple(map(float, args))]
        elif inside and op == b"l":
            points.append(tuple(map(float, args)))
        elif inside and op == b"S":
            yield COLORS[color], np.array(points)


def calibration(s, labels):
    ticks = sorted(s)
    if len(ticks) != len(labels):
        raise ValueError("Missing or repeated major tick")
    slope, offset = linear_regression(ticks, labels)
    err = max(abs(x * slope + offset - v) for x, v in zip(ticks, labels))
    return dict(ticks=ticks, labels=labels, slope=slope, offset=offset,
                max_abs_residual=round(err, 12))


def edges(trace):
    """Return seconds at each midpoint between opposite command levels."""
    t, y = trace.T
    if np.unique(y).size != 2 or not np.all(np.diff(t) > 0):
        raise ValueError("Expected a time-ordered two-level command")
    k = np.flatnonzero(np.diff(y))
    return (t[k] + t[k + 1]) / 2


def compare(first, copy):
    """Measure disagreement between two renderings without fitting any lag."""
    a, b = edges(first), edges(copy)
    ends = [v[[0, -1], 1] == v[:, 1].max() for v in [first, copy]]
    directions = [np.sign(np.diff(v[:, 1])) for v in [first, copy]]
    directions = [v[v != 0] for v in directions]
    common = [max(first[0, 0], copy[0, 0]), min(first[-1, 0], copy[-1, 0])]
    u = np.unique(np.r_[common, a, b])
    u = u[(u >= common[0]) & (u <= common[1])]
    mid = (u[:-1] + u[1:]) / 2
    state = [(np.searchsorted(e, mid) + z[0]) % 2 for e, z in zip([a, b], ends)]
    mismatch = np.diff(u)[state[0] != state[1]].sum()
    match = np.array_equal(*ends) and np.array_equal(*directions)
    report = dict(edges=[a.size, b.size], same_ends=np.array_equal(*ends),
                  same_directions=np.array_equal(*directions),
                  unequal_ms=round(float(mismatch * 1e3), 7),
                  min_spacing_ms=[round(float(np.diff(e).min() * 1e3), 7) for e in [a, b]])
    if match:
        dt = (b - a) * 1e6
        report.update(mean_signed_us=round(float(dt.mean()), 5),
                      mean_absolute_us=round(float(abs(dt).mean()), 5),
                      max_absolute_us=round(float(abs(dt).max()), 5))
    return report


def digest(a):
    # Quantize only for cross-platform verification, never for the data.
    return hashlib.sha256(np.rint(a * 1e8).astype("<i8").tobytes()).hexdigest()


def extract(data):
    ticks = {k: [] for k in ("time", "top", "middle", "bottom")}
    strokes = {}
    for color, vertices in paths(data):
        (x, y), (x1, y1) = vertices[:2]
        panel = "top" if y > 4935 else "middle" if y > 4420 else "bottom"
        if len(vertices) == 2 and color == "black":
            if y == 3964.54 and x == x1 and 41 < y1 - y < 42:
                ticks["time"].append(float(x))
            if x == 3473.23 and y == y1 and 41 < x1 - x < 42:
                ticks[panel].append(float(y))
        elif len(vertices) > 1000:
            key = KEYS[panel, color]
            if key in strokes or not np.all(np.diff(vertices[:, 0]) > 0):
                raise ValueError(f"Duplicated or nonmonotone path {key}")
            strokes[key] = (panel, color, vertices)
    if set(strokes) != set(KEYS.values()):
        raise ValueError("Expected all seven traces")
    axes = {"time": calibration(ticks["time"], [2.5, 2.6, 2.7, 2.8, 2.9, 3., 3.1]),
            "bottom": calibration(ticks["bottom"], [0., .2, .4, .6, .8, 1.])}
    for panel in ("top", "middle"):
        axes[panel] = calibration(ticks[panel], [0., .05, .1, .15])
    traces, info = {}, {}
    for name, (panel, color, v) in strokes.items():
        axes_used = [axes["time"], axes[panel]]
        trace = v * [ax["slope"] for ax in axes_used] + [ax["offset"] for ax in axes_used]
        traces[name] = trace
        t, y = trace.T
        info[name] = dict(panel=panel, color=color, vertices=len(v), sha256=digest(trace),
                          support_s=np.round(t[[0, -1]], 9).tolist(),
                          range=np.round([y.min(), y.max()], 9).tolist(),
                          max_gap_ms=round(float(np.diff(t).max() * 1e3), 7))
    checks = {k: compare(traces[k], traces[v]) for k, v in
              [("ma", "blue_copy"), ("mb", "red_copy")]}
    return traces, dict(pdf_sha256=PDF_SHA, axes=axes, traces=info, duplicates=checks)


def load():
    """Load verified native N-by-2 [seconds, displayed ordinate] arrays offline."""
    expected = json.loads(SUMMARY.read_text())["traces"]
    with np.load(CACHE, allow_pickle=False) as archive:
        result = dict(archive)
    if result.keys() != expected.keys():
        raise ValueError("Unexpected trace names")
    for name, a in result.items():
        if a.shape != (expected[name]["vertices"], 2) or digest(a) != expected[name]["sha256"]:
            raise ValueError(f"Bad cached trace {name}")
    return result


def check_report(report):
    """Allow last-place differences in least-squares coefficients."""
    recorded = json.loads(SUMMARY.read_text())
    for name, axis in report["axes"].items():
        old = recorded["axes"][name]
        for field in ("slope", "offset", "max_abs_residual"):
            np.testing.assert_allclose(axis[field], old[field], rtol=1e-12, atol=1e-12)
            old[field] = axis[field]
    if report != recorded:
        raise ValueError("Extraction differs from the recorded summary")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true", help="download PDF only if missing")
    args = p.parse_args()
    traces, report = extract(source(args.fetch))
    check_report(report)
    np.savez_compressed(CACHE, **traces)
    print("Verified", len(load()), "traces in", CACHE.name)
    print(json.dumps(report["duplicates"], indent=2))
