"""A fixed common-clock check on the new windows, with no refitting."""
from search import HERE, groups, load, save, verify_lock
from clock_bank import H
import numpy as np


def main():
    verify_lock()
    j = int(np.flatnonzero(H == 26)[0])
    out = []
    for star, seq in groups():
        scans = load(seq, "new")
        for mat, rec in zip(scans, seq, strict=True):
            eligible = int(np.isfinite(mat).sum())
            for tile in (1, 2):
                q = mat[tile, j]
                rank = int((mat >= q).sum()) if np.isfinite(q) else None
                out.append(dict(star=star, scan=rec["scan"], source=rec["source"],
                                direction="comparison" if rec["scan"] % 2 else "target",
                                tile=tile, h=26, score=float(q), cells=eligible, rank=rank,
                                top_percent=int(rank * 100 <= eligible) if rank else ""))
    save(HERE / "shared_clock.csv", out)
    for tile in (1, 2):
        for direction in ("target", "comparison"):
            rows = [r for r in out if r["tile"] == tile and r["direction"] == direction and r["rank"]]
            print(tile, direction, sum(r["top_percent"] for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()
