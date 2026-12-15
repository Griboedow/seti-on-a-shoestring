"""Recover the plotted QCL decisions from Spitz et al. (2021), Figs. 2 and 3."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import urllib.request

import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "scratch" / "spitz.pdf"
URL = "https://www.nature.com/articles/s41467-021-23527-9.pdf"
SHA256 = "42805aae7c31687b4778ef7f4f3463cc9281289b8a9f030bb2536cdc524aea79"
SIZE = 2_199_270
COLORS = {
    "original": (0.0, 0.66667, 0.0),
    "transmitter": (1.0, 0.0, 0.0),
    "receiver": (0.0, 0.66667, 1.0),
    "difference": (0.66667, 0.0, 1.0),
}
CHANNELS = list(COLORS)
# Figure, expected number of decisions, y and height of major ticks in PDF points.
AXES = {
    "fig2b": (791, 649.3, 3.1),
    "fig2d": (191, 541.2, 3.1),
    "fig2f": (191, 433.2, 3.1),
    "fig2h": (191, 325.2, 3.1),
    "fig3b": (191, 651.5, 2.9),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_pdf(blob):
    require(len(blob) == SIZE and hashlib.sha256(blob).hexdigest() == SHA256,
            "The PDF does not match the cited version.")


def download():
    if not PDF.exists():
        with urllib.request.urlopen(URL, timeout=60) as response:
            data = response.read(SIZE + 1)
        check_pdf(data)
        PDF.parent.mkdir(exist_ok=True)
        PDF.write_bytes(data)


def strokes(page):
    """Read strokes in paper coordinates, carrying PDF graphics state through q/Q."""
    state = []
    matrix, color = np.eye(3), None
    line, curves_ok = [], True
    for args, op in page.get_contents().operations:
        if op == b"q":
            state.append((matrix, color))
        elif op == b"Q":
            matrix, color = state.pop()
        elif op == b"cm":
            a, b, c, d, tx, ty = map(float, args)
            matrix = matrix @ np.array([[a, c, tx], [b, d, ty], [0, 0, 1]])
        elif op == b"RG":
            color = tuple(round(float(c), 5) for c in args)
        elif op in {b"G", b"K", b"SC", b"SCN", b"CS"}:
            color = None
        elif op in {b"m", b"l", b"c"}:
            points = np.reshape(list(map(float, args)), (-1, 2))
            points = points @ matrix[:2, :2].T + matrix[:2, 2]
            if op == b"m":
                line, curves_ok = [], True
            if op == b"c":
                # These Bezier segments only compress long constant runs.
                curves_ok = curves_ok and bool(line) and bool(
                    np.all(points[:, 1] == line[-1][1]) and
                    np.all(np.diff([line[-1][0], *points[:, 0]]) >= 0))
            line.append(points[-1])
        elif op in {b"v", b"y", b"h", b"re"}:
            curves_ok = False
        elif op in {b"S", b"s", b"B", b"B*", b"b", b"b*", b"f", b"f*", b"n"}:
            if op == b"S" and (len(line) == 2 or len(line) > 80):
                yield color, np.array(line), curves_ok
            line = []


def read_pdf(path=PDF):
    check_pdf(path.read_bytes())
    sys.path.insert(0, str(HERE / "scratch" / "deps"))
    from pypdf import PdfReader

    geometry = {}
    reader = PdfReader(path)
    for page, panels in [(4, list(AXES)[:4]), (5, ["fig3b"])]:
        traces = {key: [] for key in CHANNELS}
        ticks = []
        for color, line, valid in strokes(reader.pages[page]):
            if len(line) == 2:
                (x, y), (x2, y2) = line
                if valid and x == x2 and y2 > y:
                    ticks.append((x, y, y2 - y))
            elif color in COLORS.values():
                require(valid, "Unexpected curve in decision stroke")
                key = next(k for k in COLORS if COLORS[k] == color)
                traces[key].append(line)
        for channel, lines in traces.items():
            require(len(lines) == len(panels), f"Invalid {channel} trace count on p. {page + 1}")
            for panel, line in zip(panels, sorted(lines, key=lambda a: -a[:, 1].max())):
                geometry[f"{panel}_{channel}"] = line
        for panel in panels:
            _, y_ref, h_ref = AXES[panel]
            lo, hi = geometry[f"{panel}_original"][[0, -1], 0]
            marks = sorted(x for x, y, height in ticks if lo <= x <= hi + 0.01
                           and abs(y - y_ref) < 0.06 and abs(height - h_ref) < 0.06)
            if panel == "fig3b":
                require(len(marks) == 25, "Expected 25 marks along the axis of Fig. 3b")
                marks = [marks[i] for i in [0, 2, 7, 12, 15, 20, 24]]
            geometry[f"{panel}_ticks"] = np.array(marks)
    return geometry


def decode(line, count):
    """Two independent decoders. Only the interpolation decoder takes a count."""
    x, y = line.T
    require(len(np.unique(y)) == 2 and np.all(np.diff(x) > 0), "Expected two monotone-x levels")
    state = (y == y.max()).astype(np.uint8)
    dx = np.diff(x)
    jump = np.diff(y) != 0

    # Decode integer run lengths in isolation, using slopes as single-bit rulers.
    step = dx[jump].mean()
    spans = np.rint(dx / step).astype(int)
    require(np.all(spans >= 1) and np.all(spans[jump] == 1), "Invalid transition spans")
    by_runs = np.r_[np.repeat(state[:-1], spans), state[-1]]

    # Independently interpolate from the endpoints of the numbered bit axis.
    u = (x - x[0]) * (count - 1) / (x[-1] - x[0])
    centers = np.arange(count)
    analog = np.interp(centers, u, state)
    bits = (analog > 0.5).astype(np.uint8)
    require(np.array_equal(bits, by_runs), "Decoded runs and interpolation disagree")
    for offset in (-0.25, 0.25):
        shifted = np.interp(centers + offset, u, state)
        require(np.array_equal(bits, shifted > 0.5), "Quarter-cell perturbation failed")
    require(np.max(np.abs(u - np.rint(u))) < 0.1, "Path vertices miss the grid")
    return bits, {
        "vertices": len(line),
        "run_decoder_length": len(by_runs),
        "ones": int(bits.sum()),
        "max_vertex_error_cells": round(float(np.max(abs(u - np.rint(u)))), 6),
        "min_midlevel_margin": round(float(np.min(abs(analog - 0.5))), 6),
    }


def recover(geometry):
    audit = {"source_pdf": URL, "source_sha256": SHA256, "source_bytes": SIZE, "panels": {}}
    arrays = {"channels": np.array(CHANNELS)}
    for panel, (n, _, _) in AXES.items():
        labels = (list(range(100, 701, 100)) if panel == "fig2b"
                  else [7, 19, 59, 99, 119, 159, 191] if panel == "fig3b"
                  else list(range(20, 181, 20)))
        ticks = geometry[f"{panel}_ticks"]
        require(len(ticks) == len(labels), f"Missing labeled ticks in {panel}")
        # A separate fit uses the printed tick positions, without the path endpoints.
        pitch, origin = np.polyfit(np.array(labels) - 1, ticks, 1)
        tick_grid = origin + pitch * np.arange(n)
        lines = [geometry[f"{panel}_{key}"] for key in CHANNELS]
        require(np.array_equal(np.argsort([-p[:, 1].max() for p in lines]), [0, 3, 1, 2]),
                f"Unexpected vertical order in {panel}")
        diagnostics, streams = {}, []
        for channel, line in zip(CHANNELS, lines):
            bits, stats = decode(line, n)
            x, y = line.T
            by_ticks = np.interp(tick_grid, x, y) > (y.min() + y.max()) / 2
            require(np.array_equal(bits, by_ticks), f"Tick alignment changed {panel} {channel}")
            u = 1 + (ticks - x[0]) * (n - 1) / (x[-1] - x[0])
            tick_error = float(np.max(np.abs(u - labels)))
            require(tick_error < 0.1, f"Tick offset too large in {panel}")
            stats["max_tick_error_cells"] = round(tick_error, 6)
            stats["errors_vs_original"] = int(np.count_nonzero(bits != streams[0])) if streams else 0
            diagnostics[channel] = stats
            streams.append(bits)
        arrays[panel] = np.column_stack(streams)
        audit["panels"][panel] = {"decisions": n, "tick_labels": labels, "traces": diagnostics}
    return arrays, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="Fetch the pinned PDF if absent.")
    args = parser.parse_args()
    if args.download:
        download()
    geometry = read_pdf()
    data, audit = recover(geometry)
    np.savez_compressed(HERE / "paths.npz", **geometry)
    np.savez_compressed(HERE / "decisions.npz", **data)
    (HERE / "audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
