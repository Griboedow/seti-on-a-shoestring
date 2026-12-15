"""Instantaneous fractional brightening in ZTF g and r divided by TESS.

Run python groundbeam/colours.py from the repository root. This uses synthetic
photon counts and three instrument responses. No stellar light curves enter.
"""
import csv
import hashlib
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import numpy as np
import requests

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "scratch"
sys.path.insert(0, str(ROOT.parent))
from parallax.colours import C, H, K, FILES, TEMPS, STARS, FLARES, counts, contrasts, check_units

# Hash the two numerical VOTable columns, independent of SVO page metadata.
SVO = "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=Palomar/ZTF."
DIGEST = {
    "g": "27775a143851e0e9e35acbc71bf013749d4bc978c4bb42140e732b60874d7ad9",
    "r": "334d7856ce9110a77f8a6c22758ec84fffe0119357b12f51c518853c27543fe3",
}


def band(name):
    CACHE.mkdir(exist_ok=True)
    tess = name == "tess"
    url = FILES["tess.csv"][0] if tess else SVO + name
    path = CACHE / ("tess.csv" if tess else name + ".xml")
    shared = ROOT.parent / "parallax/scratch/tess.csv"
    if path.exists():
        raw = path.read_bytes()
    elif tess and shared.exists():
        raw = shared.read_bytes()
    else:
        r = requests.get(url, timeout=(15, 60))
        r.raise_for_status()
        raw = r.content
    if tess:
        assert hashlib.sha256(raw).hexdigest() == FILES["tess.csv"][1]
        a = np.loadtxt([s for s in raw.decode("ascii").splitlines() if s.strip()], delimiter=",")
    else:
        doc = ET.fromstring(raw)
        meta = {p.get("name"): p.get("value") for p in doc.findall(".//{*}PARAM")}
        assert meta["filterID"] == "Palomar/ZTF." + name and meta["DetectorType"] == "1"
        assert meta["WavelengthUnit"] == "Angstrom"
        a = np.array([[float(e.text) for e in row] for row in doc.findall(".//{*}TR")], dtype="<f8")
        assert hashlib.sha256(a.tobytes()).hexdigest() == DIGEST[name]
        a[:, 0] /= 10.
    nm, s = a.T
    assert np.all(np.diff(nm) > 0) and np.all((0 <= s) & (s <= 1))
    pivot = np.sqrt(np.trapezoid(s * nm, nm) / np.trapezoid(s / nm, nm))
    if not tess:
        assert abs(pivot - float(meta["WavelengthPivot"]) / 10) < .001
    if not path.exists():
        path.write_bytes(raw)
    print(f"{name} pivot {pivot:.4f} nm")
    return a


def log_slope_bounds(a, q):
    """Enclose d ln Q/dT throughout each 25 K interval of the numerical model."""
    w, s = a[:, 0] * 1e-9, a[:, 1]
    deriv = np.empty_like(q)
    for start in range(0, len(TEMPS), 64):
        t = TEMPS[start:start+64, None]
        x = H*C / (K*w*t)
        dq = 2*C*s / w**4 / np.expm1(x) * x / (t * -np.expm1(-x))
        deriv[start:start+64] = np.trapezoid(dq, w, axis=1)
    # Each Planck term increases and is convex in T since x*coth(x/2) > 2.
    # Thus Q and Q' both increase. Use opposite endpoints in Q'/Q.
    return deriv[:-1]/q[1:], deriv[1:]/q[:-1]


def main():
    rates, bounds = {}, {}
    for name in ("tess", "g", "r"):
        a = band(name)
        q = counts(a)
        check_units(a, q)
        rates[name] = contrasts(q)
        bounds[name] = log_slope_bounds(a, q)
    hot = STARS[:, None] < FLARES
    cool = (STARS[:, None] <= 4000) & (FLARES >= 7000)
    out = {}
    for name in ("g", "r"):
        assert np.all(bounds[name][0] > bounds["tess"][1])
        for label, offset in (("add", 0), ("patch", 1)):
            ratio = np.full(hot.shape, np.nan)
            np.divide(rates[name] - offset, rates["tess"] - offset, out=ratio, where=hot)
            assert np.all(ratio[hot] > 1)
            assert np.all(ratio[cool] > {"g": 3.10, "r": 1.44}[name])
            out[name + "_" + label] = ratio
            print(f"{name} {label} minimum {ratio[hot].min():.8f}, cool subset {ratio[cool].min():.8f}")
    with (ROOT / "colours.csv").open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["star_K", "flare_K", *out])
        for i, j in zip(*np.where(hot), strict=True):
            star, flare = STARS[i], FLARES[j]
            if (star % 500 == 0 and flare % 1000 == 0) or (star, flare) == (7000, 7025):
                writer.writerow([star, flare, *(f"{v[i, j]:.8f}" for v in out.values())])


if __name__ == "__main__":
    main()
