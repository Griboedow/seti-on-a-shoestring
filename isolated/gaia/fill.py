"""Find the additional ESA row groups containing targeted stars outside the region test."""

import io
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from archive import ROOT, read, write
from delivery import stage

sys.path.insert(0, str(ROOT.parent / "sky"))
from bulk import CDN, REGIONS, SCR, block, get
from sidelist import extract


def region_for_cell(cell):
    return hex(cell // 256)[2:].upper() + np.base_repr(cell % 256, 4).zfill(4)


def relevant():
    s = read("sample.csv.gz")
    names = {c: region_for_cell(c) for c in s.cell.unique()}
    index = SCR / "sizes"
    for k, line in enumerate(index.read_text().splitlines()):
        stem, n = line.split()
        reg = stem.split("=")[1].split("/")[0]
        if reg in REGIONS:
            continue
        cells = [c for c, r in names.items() if r.startswith(reg) or reg.startswith(r)]
        if cells:
            yield k, CDN + stem[2:], int(n), s[s.cell.isin(cells)].source_id.to_numpy()


def locate():
    rows = []
    for k, url, n, ids in relevant():
        dest = SCR / f"footer{k}.dat"
        if not dest.exists():
            dest.write_bytes(block(url, n, max(0, n - 65536), n))
            time.sleep(0.35)
        meta = pq.read_metadata(io.BytesIO(dest.read_bytes()))
        for j in range(meta.num_row_groups):
            c = meta.row_group(j).column(1)
            assert c.path_in_schema == "source_id"
            a, b = c.statistics.min, c.statistics.max
            found = np.count_nonzero((ids >= a) & (ids <= b))
            if found:
                rows.append(
                    {
                        "index": k,
                        "url": url,
                        "size": n,
                        "group": j,
                        "first": a,
                        "last": b,
                        "targets": found,
                    }
                )
    z = pd.DataFrame(rows)
    print(
        "Additional files",
        z.url.nunique(),
        "groups",
        len(z),
        "IDs in ranges",
        z.targets.sum(),
        flush=True,
    )
    write(z, "pieces.csv")
    return z


def one(index, g):
    url = g.url.iloc[0]
    groups = g.group.tolist()
    dest = SCR / f"part_extra_{index}.side.gz"
    if not dest.exists():
        p, _ = get(url, int(g["size"].iloc[0]), workers=1, groups=groups)
        extract(p, dest, groups)
        p.unlink()
        time.sleep(2)
    print(
        time.strftime("%T", time.gmtime()),
        index,
        Path(url).name,
        groups,
        dest.stat().st_size,
        flush=True,
    )


if __name__ == "__main__":
    z = locate() if "--locate" in sys.argv else read("pieces.csv")
    if "--fetch" in sys.argv:
        for index, g in z.groupby("index"):
            one(index, g)
        stage()
