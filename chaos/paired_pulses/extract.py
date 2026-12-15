"""Recover the two published, aligned pulse-amplitude tracks from arXiv:2201.05763v1."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import tarfile
import zlib

import numpy as np


ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT / "scratch"
SOURCE = SCRATCH / "2201.05763v1.tar.gz"
TABLE = SCRATCH / "pulses.csv"
AUDIT = ROOT / "audit.json"
URL = "https://arxiv.org/src/2201.05763v1"
SOURCE_SHA = "395fbbd05a7a8a0899e96a70861ce3ad99d407b41423a031a0613093f0c826fd"
FIG2, FIG4 = "compareParkesFAST.pdf", "compareMethods.pdf"
FIG_SHA = {
    FIG2: "6ea67b499ef490d2da879b7e7f93a666d6130a7316bb56aae9e63d5e7b0981f1",
    FIG4: "487265bca83f136b6587cc8c007727eb33894809935e340ac296ba460e86a02e",
}
HEADER = "pulse,parkes,fast,paper_reject"
N = 3900
ORIGIN = np.array([80.2568, 143.7129])
STEP = np.array([12 / 6467, 30 / 4535])  # FAST, Parkes per 0.1 pt


def sha(b):
    return hashlib.sha256(b).hexdigest()


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def streams(pdf):
    """Inflated streams in physical file order in the pinned Illustrator PDFs."""
    out = []
    for hit in re.finditer(rb"(?<!end)stream\r?\n", pdf):
        try:
            out.append(zlib.decompress(pdf[hit.end():]))
        except zlib.error:
            pass
    return out


def lines(data):
    return np.array(re.findall(rb"([\d.]+) ([\d.]+) m\r([\d.]+) ([\d.]+) L\rS", data),
                    dtype=float)


def visible_crosses(page):
    # The rendered PDF draws each group of 100 crosses back to front.
    layer = page.split(b"1 0.09 0.545 RG")[1].split(b"0 0 0 RG")[0]
    groups = []
    for x, y, body in re.findall(rb"q 1 0 0 1 ([-\d.]+) ([-\d.]+) cm\n(.*?)\nS\nQ",
                                 layer, flags=re.S):
        arm = np.array(re.findall(rb"([-\d.]+) ([-\d.]+) m\n([-\d.]+) ([-\d.]+) l",
                                  body), dtype=float)
        require(arm.shape == (200, 4), "Unexpected page marker batch")
        center = (arm[:, :2] + arm[:, 2:]) / 2 + [float(x), float(y)]
        require(np.max(abs(center[::2] - center[1::2])) < .003, "Broken page crosses")
        groups.append(center[::2][::-1])
    require(len(groups) == 39, "Missing page marker batches")
    return np.concatenate(groups)


def amplitudes(pdf):
    c = streams(pdf)
    require(len(c) == 9, "Unexpected Fig. 2 stream layout")
    # The first label in the PDF text is rotated. Read the transformation matrices.
    require(b"0 25 -25 0 21.4541 90.8281 Tm\n[(Parkes flux" in c[0] and
            b"25 0 0 25 212.1572 8.1172 Tm\n(FAST flux" in c[0], "Axis labels changed")
    z = lines(b"".join(c[3:9]))
    require(z.shape == (42 + N * 2, 4), "Unexpected Fig. 2 marker count")
    require(np.max(abs(z[21:42:3, 0] - np.linspace(80.2568, 726.957, 7))) < .06 and
            np.max(abs(z[:21:3, 1] - np.linspace(68.1123, 521.6118, 7))) < .06,
            "Unexpected Fig. 2 axes")
    v, h = z[42::2], z[43::2]
    require(np.max(abs(v[:, 2:] - v[:, :2] - [0, 6.3])) < .002 and
            np.max(abs(h[:, 2:] - h[:, :2] - [6.3, 0])) < .002 and
            np.max(abs((v[:, :2] + v[:, 2:] - h[:, :2] - h[:, 2:]) / 2)) < .002,
            "Broken Fig. 2 marker")
    raw = np.column_stack((v[:, 0], h[:, 1]))
    page = visible_crosses(c[0])
    page_error = np.max(abs(raw - page))
    grid = np.rint((raw - ORIGIN) * 10)
    grid_error = np.max(abs(raw - ORIGIN - grid / 10))
    require(page_error < .003 and grid_error < .002, "Inconsistent Fig. 2 coordinates")
    require(np.array_equal(grid, np.rint((page - ORIGIN) * 10)), "Page and grid differ")
    return grid * STEP, dict(page_error_pt=round(float(page_error), 5),
                             grid_error_pt=round(float(grid_error), 5))


def chronology(pdf, xy):
    # Illustrator stores two runs of consecutive chunks in rotated file order.
    m = streams(pdf)
    require(len(m) == 23 and m[15].startswith(b"%!PS-Adobe"), "Fig. 4 layout changed")
    em = b"".join(m[15:] + m[5:15])
    # Each circle has four cubic segments. Some outlines share a single move-to.
    curve = np.array(re.findall(rb"([\d.]+) ([\d.]+) [cC]\r", em), dtype=float)
    require(curve.shape == (3844 * 4, 2), "Missing Fig. 4 circles")
    top, left, bottom, right = curve.reshape(-1, 4, 2).transpose(1, 0, 2)
    require(np.max(abs(right - left - [6.048, 0])) < .003 and
            np.max(abs(top - bottom - [0, 6.048])) < .003, "Broken Fig. 4 circles")
    d = lines(em)
    diag = d[np.all(np.abs(np.abs(d[:, 2:] - d[:, :2]) - 6.479) < .003, axis=1)]
    require(diag.shape == (112, 4), "Missing Fig. 4 crosses")
    centers = (diag[:, :2] + diag[:, 2:]) / 2
    require(np.max(abs(centers[::2] - centers[1::2])) < .002, "Broken Fig. 4 crosses")
    crosses = centers[::2]
    pos = (crosses[:, 0] - 61.1011) * N / 642.528
    reject = np.rint(pos).astype(int)
    index_error = np.max(abs(pos - reject))
    require(index_error < .23 and np.all(np.diff(reject) > 0) and
            0 <= reject[0] and reject[-1] < N, "Ambiguous Fig. 4 reject index")
    mask = np.zeros(N, dtype=bool)
    mask[reject] = True
    # Circle x coordinates alone cannot reliably distinguish adjacent rotations.
    ok = np.flatnonzero(~mask)
    local_error = np.max(abs((right[:, 0] - 64.124) * N / 642.528 - ok))
    require(local_error < .85 and np.all(np.diff(right[:, 0]) >= 0), "Fig. 4 order")
    published = np.empty(N)
    published[mask] = crosses[:, 1] - 357.0669
    published[~mask] = right[:, 1] - 357.0669
    require(np.max(abs(published[~mask])) < 47.38 < np.min(abs(published[mask])),
            "Fig. 4 acceptance boundary")
    # Audit only. No fitted values, residuals or normalized flux enter the table.
    x, y = xy.T
    coeff = np.polyfit(x, y, 2)
    matches = np.sign(y - np.polyval(coeff, x)) == np.sign(published)
    accepted_matches, rejected_matches = int(matches[~mask].sum()), int(matches[mask].sum())
    require((accepted_matches, rejected_matches) == (3822, 56), "Fig. 4 sign alignment")
    return mask, dict(accepted=len(ok), rejected=len(reject),
                      accepted_sign_matches=accepted_matches, rejected_sign_matches=rejected_matches,
                      max_reject_index_error=round(float(index_error), 5),
                      max_circle_index_error=round(float(local_error), 5),
                      parkes_from_fast_quadratic=coeff.round(7).tolist())


def extract(blob):
    require(sha(blob) == SOURCE_SHA, "Unexpected arXiv source hash")
    with tarfile.open(fileobj=io.BytesIO(blob), mode="r:gz") as archive:
        figures = {name: archive.extractfile(name).read() for name in FIG_SHA}
    require({k: sha(v) for k, v in figures.items()} == FIG_SHA, "Figure hash mismatch")
    xy, checks = amplitudes(figures[FIG2])
    mask, order = chronology(figures[FIG4], xy)
    rows = [HEADER] + [f"{i},{p:.8f},{f:.8f},{int(mask[i])}" for i, (f, p) in enumerate(xy)]
    table = ("\n".join(rows) + "\n").encode("ascii")
    audit = dict(source_sha256=sha(blob), figure_sha256=FIG_SHA, table_sha256=sha(table),
                 rows=len(xy), **checks, **order)
    return table, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Download the source if absent")
    args = parser.parse_args()
    if not SOURCE.is_file():
        if not args.fetch:
            parser.error("No cached source. Run with --fetch first.")
        import requests
        response = requests.get(URL, timeout=(15, 60))
        response.raise_for_status()
        require(sha(response.content) == SOURCE_SHA, "Unexpected arXiv source hash")
        SCRATCH.mkdir(parents=True, exist_ok=True)
        SOURCE.write_bytes(response.content)
    table, audit = extract(SOURCE.read_bytes())
    if AUDIT.is_file():
        require(json.loads(AUDIT.read_text(encoding="utf-8")) == audit, "Audit mismatch")
    else:
        AUDIT.write_bytes((json.dumps(audit, indent=2, sort_keys=True) + "\n").encode("ascii"))
    TABLE.write_bytes(table)
    print(f"Recovered {audit['rows']} paired amplitudes in {TABLE}")


if __name__ == "__main__":
    main()
