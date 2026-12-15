"""Reproduce Fig. 4 branch separations without storing the individual traces."""
import argparse
from collections import defaultdict
import hashlib
import io
import json
from pathlib import Path
import re

import numpy as np


HERE = Path(__file__).resolve().parent
PDF = HERE / "scratch" / "nosan.pdf"
URL = "https://arxiv.org/pdf/1901.07764"
SHA = "e835739a35ca51974f8efcedb390eab51aaa8e86d8649cc1b34a989a36ca544b"
COLORS = {
    "0.9804 0.4392 0.4392": "67",
    "1.0000 0.4902 0.7686": "12.5",
    "0.7294 0.4588 1.0000": "6.7",
    "0.5608 0.6118 1.0000": "2",
    "0.3098 0.7412 1.0000": "0.33",
}
PANELS = ("on", "off")
PAIR = r"([0-9.-]+) ([0-9.-]+) "
SQUARE = re.compile(r"^/CS9 cs ([0-9. ]+) scn\n" + PAIR + r"m\n"
                    + (PAIR + r"l\n")*3 + r"h\n([bf])\*", re.M)
LINE = re.compile("^" + PAIR + r"m\n" + PAIR + r"l\nS", re.M)


def source(fetch):
    from pypdf import PdfReader

    if not PDF.exists() and fetch:
        import requests
        response = requests.get(URL, timeout=(15, 60))
        response.raise_for_status()
        data = response.content
    else:
        data = PDF.read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("Unexpected manuscript digest")
    if not PDF.exists():
        PDF.parent.mkdir(exist_ok=True)
        PDF.write_bytes(data)
    form = PdfReader(io.BytesIO(data)).pages[2]["/Resources"]["/XObject"]["/Im4"]
    return form.get_data().replace(b"\r", b"").decode("latin1")


def axes(text):
    def fit(coords, labels, tol):
        x = np.sort(coords)
        m, b = np.polyfit(x, labels, 1)
        error = np.max(np.abs(m*x+b-labels))
        assert m > 0 and error < tol
        return dict(ticks=x.tolist(), slope=round(float(m), 12),
                    offset=round(float(b), 12), max_residual=round(float(error), 9))

    ticks = defaultdict(list)
    for path in LINE.findall(text):
        x, y, x1, y1 = map(float, path)
        key = PANELS[int(x > 130)]
        if x == x1 and 3 < y-y1 < 3.2:
            ticks[key, "gate"].append(x)
        if y == y1 and 3 < x-x1 < 3.2:
            ticks[key, "phase"].append(y)
    return {key: dict(gate=fit(ticks[key, "gate"], [-.3, 0, .3], .001),
                      phase=fit(ticks[key, "phase"], [0, 2, 4, 6], .002))
            for key in PANELS}


def squares(text, scales):
    groups = defaultdict(list)
    for match in SQUARE.finditer(text):
        color, *nums, kind = match.groups()
        x, y, x2, y2, x3, y3, x4, y4 = map(float, nums)
        # Nine markers clipped at the top are drawn vertical edge first.
        assert ((x == x4 and x2 == x3 and y == y2 and y3 == y4) or
                (x == x2 and x3 == x4 and y == y4 and y2 == y3))
        full = kind == "b"
        if full:
            assert .93 < x3-x < .94 and .93 < y-y3 < .94
        panel = PANELS[int(x > 130)]
        a, b = scales[panel]["gate"], scales[panel]["phase"]
        gate = a["slope"]*(x+x3)/2 + a["offset"]
        phase = b["slope"]*(y+y3)/2 + b["offset"]
        groups[panel, COLORS[color]].append((gate, phase, full))
    assert sum(map(len, groups.values())) == 58683
    return groups


def direction(gate):
    """Use only the gate, including at the edges of clipped segments."""
    run = np.r_[True, np.diff(gate) != 0]
    distinct = gate[run]
    delta = np.diff(distinct)
    signs = np.sign(delta).astype(int)
    changes = np.flatnonzero(signs[1:] != signs[:-1])+1
    assert len(changes) >= 2 and np.min(abs(distinct[changes])) > .37
    signs[abs(delta) > .04] = 0
    left, right = np.r_[0, signs], np.r_[signs, 0]
    tags = np.sign(left + right)[np.cumsum(run)-1]
    return tags, dict(turns=len(changes), gaps=int((signs == 0).sum()),
                      up=int((tags == 1).sum()), down=int((tags == -1).sum()),
                      skipped=int((tags == 0).sum()),
                      min_turn_V=round(float(np.min(abs(distinct[changes]))), 6))


def sample(gate, phase, grid, interpolate):
    """Return one circular phase per query, plus distance to the essential support."""
    x, group = np.unique(gate, return_inverse=True)
    assert x.min() < -.37 and x.max() > .37
    phasor = np.exp(1j*np.pi*phase)
    z = (np.bincount(group, phasor.real) + 1j*np.bincount(group, phasor.imag))
    z /= np.bincount(group)
    z = np.where(abs(z) >= 1e-9, z/np.maximum(abs(z), 1e-9), np.nan+0j)
    right = np.searchsorted(x, grid)
    i, j = np.maximum(0, right-1), np.minimum(len(x)-1, right)
    di, dj = abs(x[i]-grid), abs(x[j]-grid)
    if interpolate:
        # A query on an exact sample needs no second point.
        between = (grid >= x[0]) & (grid <= x[-1])
        weight = di/np.maximum(di+dj, 1e-15)
        out = np.where(dj == 0, z[j], (1-weight)*z[i]+weight*z[j])
        distance = np.where(between, np.where(dj == 0, 0, np.maximum(di, dj)), np.inf)
    else:
        out, distance = np.where(di <= dj, z[i], z[j]), np.minimum(di, dj)
    return np.where((distance <= .04) & (abs(out) >= 1e-9), out, np.nan+0j), distance


def margins(gate, phase, labels, n=80, interpolate=False):
    centers = (np.arange(n)+.5)*(.8/n)-.4
    (a, da), (b, db) = [sample(gate[labels == k], phase[labels == k], centers, interpolate)
                        for k in (1, -1)]
    return abs(np.angle(a*np.conj(b)))/np.pi, np.maximum(da, db)


def rounded(values):
    return [round(float(x), 8) if np.isfinite(x) else None for x in values]


def reduce_trace(rows):
    x, phase, full = np.asarray(rows).T
    all_dirs, _ = direction(x)
    keep = full == 1
    v, p = x[keep], phase[keep]
    tags, diag = direction(v)
    reverse, _ = direction(v[::-1])
    assert np.array_equal(-reverse[::-1], tags)
    d, distance = margins(v, p, tags)
    reversed_d, _ = margins(v[::-1], p[::-1], reverse)
    np.testing.assert_allclose(d, reversed_d, atol=1e-12, equal_nan=True)
    diag.update(full=len(v), clipped=len(x)-len(v))
    return dict(order=diag, nearest=rounded(d), max_distance_V=rounded(distance),
                fine=rounded(margins(v, p, tags, 160)[0]),
                interpolated=rounded(margins(v, p, tags, 80, True)[0]),
                with_edges=rounded(margins(x, phase, all_dirs)[0]))


def extract(fetch=False):
    text = source(fetch)
    scales = axes(text)
    groups = squares(text, scales)
    series = {t: {panel: reduce_trace(groups[panel, t]) for panel in PANELS}
              for t in COLORS.values()}
    return dict(source_sha256=SHA, units="separation/pi, gate distances in volts",
                axes=scales, series=series)


def widths(margins_pi, cutoff=.5):
    d = np.asarray(margins_pi, dtype=float)
    size = len(d)
    passing = d >= cutoff
    mid = size//2
    i, j = mid, mid
    if passing[mid-1] and passing[mid]:
        while i > 0 and passing[i-1]:
            i -= 1
        while j < size and passing[j]:
            j += 1
    dv = .8/size
    return dict(width=round(float(sum(passing))*dv, 4), central=round((j-i)*dv, 4),
                missing=round(float(sum(~np.isfinite(d)))*dv, 4))


def compare(pair, method):
    result = {}
    for panel in PANELS:
        data = pair[panel]
        d = np.array(data[method] if method in ("fine", "interpolated", "with_edges")
                     else data["nearest"], dtype=float)
        if method == "tight":
            d[np.array(data["max_distance_V"]) > .01] = np.nan
        cutoff = {"lower": .45, "higher": .55}.get(method, .5)
        result[panel] = widths(d, cutoff)
    diff = result["on"]["width"] - result["off"]["width"]
    result["difference_V"] = [round(diff - result["off"]["missing"], 4),
                              round(diff + result["on"]["missing"], 4)]
    return result


def scores(data):
    report = {}
    for method in ("nearest", "fine", "interpolated", "lower", "higher", "with_edges", "tight"):
        trial = {t: compare(pair, method) for t, pair in data["series"].items()}
        slow, fast = trial["67"]["difference_V"], trial["0.33"]["difference_V"]
        trial["passed"] = slow[0] >= .1 and fast[1] < .1
        report[method] = trial
    return report


def encode(obj):
    """One line per array to keep the numerical record reviewable."""
    text = json.dumps(obj, indent=2, allow_nan=False)
    return (re.sub(r"\[[^\[\]]*\]", lambda m: " ".join(m[0].split()), text)+"\n").encode()


def save_or_check(name, obj):
    path = HERE / name
    if not path.exists():
        path.write_bytes(encode(obj))
    if json.loads(path.read_bytes()) != obj:
        raise ValueError(f"{name} differs from replay")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Download the pinned PDF if absent.")
    data = extract(parser.parse_args().fetch)
    save_or_check("margins.json", data)
    result = scores(data)
    save_or_check("scores.json", result)
    print(json.dumps(result["nearest"], indent=2))
