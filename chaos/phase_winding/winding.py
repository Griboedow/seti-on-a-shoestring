"""Audit angular support in published phase-return diagrams, without time labels."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SCR = HERE / "scratch"
TAU = 2*np.pi
PAPERS = [
    {
        "name": "2006",
        "url": "https://sgtnd.narod.ru/papers0/2006JETPE.pdf",
        "sha": "651c007d32a5f2b4f87181c28db4a40f4fad1b70379477c4da7f193c2e32f9d6"
    },
    {
        "name": "2008",
        "url": "https://journals.ioffe.ru/pjtf/2008/18/p1-8.pdf",
        "sha": "bd6bbc1fa9e148925c892aabeb066405af4080957e8c6afb8fd625f4827583b8"
    }
]
# Frames are the PDF vector rectangles (lower origin in page coordinates).
# The two 2006 rectangles have negative height in the page content stream.
PANELS = [
    ("N8", "2006", 7, "/Im16", (633, 628), (356.845, 722.163, 146.9, -147.098)),
    ("N4", "2006", 7, "/Im17", (633, 631), (356.845, 514.416, 146.9, -146.898)),
    ("N6", "2008", 4, "/Im3", (877, 871), (250.814, 540.228, 73.804, 72.274)),
    ("N6_sim", "2008", 4, "/Im4", (867, 867), (250.814, 655.0, 73.804, 72.274)),
]


def sha(name):
    return hashlib.sha256((HERE / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def pin(name, payload):
    path = HERE / name
    if not path.exists():
        path.write_bytes((json.dumps(payload, indent=2, sort_keys=True) + "\n").encode())
    if json.loads(path.read_text()) != payload:
        raise ValueError(f"{name} changed")


def get(paper, fetch):
    path = SCR / (paper["name"] + ".pdf")
    if fetch and not path.exists():
        import requests
        response = requests.get(paper["url"], timeout=(12, 60))
        response.raise_for_status()
        blob = response.content
    else:
        blob = path.read_bytes()
    if hashlib.sha256(blob).hexdigest() != paper["sha"]:
        raise ValueError("Unexpected paper digest")
    if not path.exists():
        SCR.mkdir(exist_ok=True)
        path.write_bytes(blob)
    return blob


def extract(page, key, size, rect):
    ops = page.get_contents().operations
    assert any(op == b"re" and tuple(map(float, v)) == rect for v, op in ops)
    idx, = [j for j, (v, op) in enumerate(ops) if op == b"Do" and v[0] == key]
    v, op = ops[idx-1]
    a, b, c, d, x0, y0 = map(float, v)
    assert op == b"cm" and b == c == 0 and a > 0
    im = page.images[key].image
    assert im.size == size and im.mode == "1"
    w, h = size
    row, col = np.where(np.asarray(im.convert("L")) < 128)
    x = x0 + a*(col+.5)/w
    y = y0 + d*(1-(row+.5)/h)
    l, top, width, height = rect
    bottom, top = sorted([top, top+height])
    inside = (x >= l) & (x <= l+width) & (y >= bottom) & (y <= top)
    meta = dict(image=key, pixels=size, transform=[a, b, c, d, x0, y0],
                frame=[l, bottom, l+width, top], all_ink=len(x), kept=int(inside.sum()))
    return x[inside], y[inside], np.array([a/w, abs(d)/h]), meta


def axes(page, year, frame, method):
    l, bottom, right, top = frame
    if method == "frame":
        low = -np.pi/2 if year == "2006" else 0.
        slopes = TAU / np.array([right-l, top-bottom])
        return slopes, low-slopes*[l, bottom], low
    # Match the vector origins of tick marks, excluding text outlines.
    points = [tuple(map(float, args)) for args, op in page.get_contents().operations if op == b"m"]
    xt = sorted({x for x, y in points if abs(y-bottom)<.002 and l <= x <= right})
    yt = sorted({y for x, y in points if x == l and bottom-.002 <= y <= top})
    # In the simulation panel the vertical x=0 tick and horizontal y=0
    # tick start 0.001 pt apart. Keep the horizontal tick for the y fit.
    if len(yt) == 8 and yt[1]-yt[0] < .002:
        yt = yt[1:]
    assert len(xt) == 4 and len(yt) == 7
    fits = np.array([np.polyfit(ticks, [0., 2., 4., 6.], 1) for ticks in [xt, yt[::2]]])
    assert np.allclose(fits[:, 0], [.08513, .08632], atol=.0001)
    return fits[:, 0], fits[:, 1], 0.


def shortest(angles, fraction=1.):
    """Minimum half-width and center of a circular covering arc."""
    z = np.sort(np.remainder(angles, TAU))
    n = len(z)
    k = int(np.ceil(n*fraction))
    w = np.r_[z, z+TAU][k-1:k-1+n] - z
    j = np.argmin(w)
    return w[j]/2, (z[j]+w[j]/2) % TAU


def cells(x, y, g, n, low):
    ix = np.floor((x-low)*n/TAU).astype(int) % n
    residual = y-g*x
    count = np.bincount(ix, minlength=n)
    z = np.bincount(ix, weights=np.cos(residual), minlength=n)
    t = np.bincount(ix, weights=np.sin(residual), minlength=n)
    keep = count > 0
    return (z[keep]+1j*t[keep])/count[keep]


def analyze(fetch):
    from pypdf import PdfReader
    papers = {p["name"]: PdfReader(io.BytesIO(get(p, fetch))) for p in PAPERS}
    scores, widths, geometry = [], [], {}
    for panel, year, index, key, size, rect in PANELS:
        page = papers[year].pages[index]
        x, y, px, meta = extract(page, key, size, rect)
        assert np.sign(meta["transform"][3]) == (1 if year == "2006" else -1)
        geometry[panel] = meta
        for method in (["frame"] if year == "2006" else ["ticks", "frame"]):
            slope, offset, low = axes(page, year, meta["frame"], method)
            u, v = slope[:, None]*[x, y] + offset[:, None]
            step = slope * px
            meta[method] = dict(rad_per_pt=slope.tolist(), intercept=offset.tolist(),
                                deg_per_pixel=np.degrees(step).tolist())
            for n in (32, 64, 128):
                for g in range(-4, 5):
                    z = cells(u, v, g, n, low)
                    row = dict(panel=panel, axis=method, cells=n, g=g, occupied=len(z))
                    scores.append(dict(**row, strength=float(abs(z.mean()))))
                    if abs(g) == 2:
                        assert (np.abs(z) > 1e-10).all()
                        radius, center = shortest(v-g*u)
                        center_radius = shortest(np.angle(z))[0]
                        trim = shortest(np.angle(z), .95)[0]
                        error = 2*(abs(g)*step[0]+step[1])
                        degrees = np.degrees([center, radius, center_radius, trim, error,
                                              max(0., radius-error), min(np.pi, radius+error)])
                        widths.append(dict(**row, **dict(zip(
                            ["offset_deg", "ink_deg", "centers_deg", "cover95_deg",
                             "two_px_deg", "lower_deg", "upper_deg"], degrees))))
    return geometry, scores, widths


def save(name, table):
    dest = HERE / name
    keys = list(table[0])
    if not dest.exists():
        with dest.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
            writer.writeheader()
            for row in table:
                writer.writerow({k: format(v, ".11g") if isinstance(v, float) else v for k, v in row.items()})
    with dest.open(newline="") as f:
        old = list(csv.DictReader(f))
    assert len(old) == len(table)
    for a, b in zip(old, table):
        for k in keys:
            if k in ["axis", "panel"]:
                assert a[k] == b[k]
            else:
                np.testing.assert_allclose(float(a[k]), b[k], rtol=1e-9, atol=1e-9)


def run(fetch=False):
    assert json.loads((HERE / "plan.json").read_text())["protocol.md"] == sha("protocol.md")
    pin("parser.json", {p: sha(p) for p in ["plan.json", "protocol.md", "winding.py"]})
    geo, scores, widths = analyze(fetch)
    # Store aggregate calibration only, rounded for numerical portability.
    geo = json.loads(json.dumps(geo), parse_float=lambda v: round(float(v), 10))
    pin("geometry.json", geo)
    save("strength.csv", scores)
    save("width.csv", widths)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true", help="download missing papers")
    run(p.parse_args().fetch)
