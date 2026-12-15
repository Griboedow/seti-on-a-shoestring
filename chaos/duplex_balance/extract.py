"""Extract only Figure 4 into memory. No sample arrays are written."""
import hashlib
import io
import sys
import urllib.request
from statistics import linear_regression

import numpy as np
from lock import HERE, SHA, URL

PANELS = {"U": "a", "Rb": "a", "V": "b", "Ra": "b",
          "B": "c", "Y": "c", "A": "d", "X": "d"}


def source(fetch=False):
    for path in (HERE / "scratch" / "wagemakers.pdf", HERE.parent / "duplex" / "scratch" / "wagemakers.pdf"):
        if path.is_file():
            blob = path.read_bytes()
            break
    else:
        if not fetch:
            raise FileNotFoundError("Place the cited manuscript locally or use --fetch")
        with urllib.request.urlopen(URL, timeout=60) as res:
            blob = res.read(643487)
    if hashlib.sha256(blob).hexdigest() != SHA:
        raise ValueError("Unexpected manuscript SHA-256")
    return blob


def paths(blob):
    # The manuscript draws the figure in units of 0.1 PDF point.
    sys.path.insert(0, str(HERE.parent / "qcl_light" / "scratch" / "deps"))
    from pypdf import PdfReader
    reader = PdfReader(io.BytesIO(blob))
    stack, color, scale, dashed, inside = [], (0., 0., 0.), 1., False, False
    points = []
    for args, op in reader.pages[3].get_contents().operations:
        if op == b"q":
            stack.append((color, scale, dashed))
        elif op == b"Q":
            color, scale, dashed = stack.pop()
        elif op == b"cm":
            a, b, c, d, x, y = map(float, args)
            scale = scale*a if a == d and b == c == x == y == 0 else np.nan
        elif op == b"RG":
            color = tuple(map(float, args))
        elif op == b"G":
            color = (float(args[0]),)*3
        elif op == b"d":
            dashed = bool(args[0])
        elif op == b"re":
            if inside:
                break
            inside = tuple(map(float, args)) == (3113.46, 6214.59, 2554.09, 1973.64)
        elif inside and op == b"m":
            points = [tuple(map(float, args))]
        elif inside and op == b"l":
            points.append(tuple(map(float, args)))
        elif inside and op == b"S":
            if scale != .1:
                raise ValueError("Unknown drawing transform")
            yield np.array(points), color, dashed
            points = []


def fit(ticks, labels):
    ticks = sorted(ticks)
    if len(ticks) != len(labels):
        raise ValueError("Unexpected tick count")
    gain, zero = linear_regression(ticks, labels)
    err = max(abs(gain*x+zero-y) for x, y in zip(ticks, labels))
    return dict(count=len(ticks), gain=float(gain), zero=float(zero), max_tick_error=float(err))


def panel(x, y):
    return ("a" if y > 7190 else "b") if x < 4400 else ("c" if y > 7190 else "d")


def extract(fetch=False):
    raw = {}
    ticks = {k: ([], []) for k in "abcd"}
    for v, color, dashed in paths(source(fetch)):
        if len(v) == 2:
            x, y = v[0]
            dx, dy = v[1]-v[0]
            p = panel(x, y)
            if dx == 0 and 39 < dy < 40:
                ticks[p][0].append(x)
            if dy == 0 and 39 < dx < 40:
                ticks[p][1].append(y)
        elif len(v) > 1000:
            p = panel(*v.mean(axis=0))
            if color not in ((0, 0, 0), (1, 0, 0)):
                raise ValueError("Unexpected stroke color")
            k = {"a": ("U", "Rb"), "b": ("V", "Ra"), "c": ("Y", "B"),
                 "d": ("X", "A")}[p][bool(color[0]) if p in "ab" else dashed]
            if k in raw or len(v) != 1253-int(dashed) or not np.all(np.diff(v[:, 0]) > 0):
                raise ValueError("Ambiguous trace")
            raw[k] = v
    if set(raw) != set(PANELS):
        raise ValueError("Missing paths")
    axes = {}
    for p, (tx, ty) in ticks.items():
        labels = (0., .5, 1., 1.5) if p in "ab" else (0., .2, .4, .6, .8, 1.)
        axes[p] = dict(time_ms=fit(tx, (300., 400., 500.)), level=fit(ty, labels))
    traces, report = {}, {}
    for k, v in raw.items():
        spec = axes[PANELS[k]]
        x, y = [v[:, i]*a["gain"] + a["zero"] for i, a in enumerate(spec.values())]
        traces[k] = np.stack((x, y))
        gaps = np.diff(x)
        digest = hashlib.sha256(np.rint(v*100).astype("<i8").tobytes()).hexdigest()
        report[k] = dict(panel=PANELS[k], vertices=len(x), xy_digest=digest,
                         support_ms=[x[0], x[-1]], range_units=[y.min(), y.max()],
                         mean_step_ms=gaps.mean(), min_step_ms=gaps.min(), max_step_ms=gaps.max())
    return traces, dict(manuscript=SHA, axes=axes, traces=report)
