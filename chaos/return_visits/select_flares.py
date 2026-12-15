"""Reproduce the flare-star sample without reading any validation photometry."""
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCR = HERE / "scratch"
SYNC = ROOT / "sync"
URL = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
       "-source=J%2FAJ%2F159%2F60%2Ftable2&-out.all=1&-out.max=unlimited")
EXCLUDED = ["../joint_optical/forecast.csv", "../grammar_visits/selection.csv"]
ECHO = ["../../echoes/"+prefix+"manifest.csv" for prefix in ("", "additional_", "fast_", "fast_additional_")]


def compact():
    """Rebuild the compact inputs from the two public sources."""
    import requests
    SCR.mkdir(exist_ok=True)
    cat = SCR / "catalog.tsv"
    if not cat.exists():
        response = requests.get(URL, timeout=(15, 60))
        response.raise_for_status()
        cat.write_bytes(response.content)
    lines = [r for r in cat.read_text(encoding="utf-8").splitlines() if not r.startswith("#") and r.strip()]
    q = pd.read_csv(io.StringIO("\n".join(lines[:1]+lines[3:])), sep="\t", skipinitialspace=True)
    q = q[["TIC", "Nout", "Nfl", "Amp_max", "Amp_mean", "Prot", "Dup"]].rename(columns={"TIC": "TICID"})
    assert len(q) == 1228 and q.TICID.is_unique and q.Nfl.sum() == 8695
    frames = []
    pinned = {v["name"]: v["sha256"] for v in json.loads((SYNC / "source_hashes.json").read_text())}
    for sector in range(3, 97):
        source = SYNC / f"cache/sector_{sector:03}.csv"
        assert hashlib.sha256(source.read_bytes()).hexdigest() == pinned[source.name]
        frame = pd.read_csv(source, comment="#")
        subset = frame.loc[frame.TICID.isin(q.TICID), ["TICID", "Camera", "CCD", "Tmag"]].copy()
        subset["sector"] = sector
        frames.append(subset)
    visits = pd.concat(frames, ignore_index=True)
    source_info = dict(url=URL, raw_sha256=hashlib.sha256(cat.read_bytes()).hexdigest(),
                       doi="10.26093/cds/vizier.51590060", table="J/AJ/159/60/table2")
    for name, table in [("catalogue", q), ("pointings", visits)]:
        b = table.to_csv(index=False, lineterminator="\n").encode()
        source_info[name+"_sha256"] = hashlib.sha256(b).hexdigest()
        (HERE / f"{name}.csv.gz").write_bytes(gzip.compress(b, mtime=0))
    (HERE / "sources.json").write_text(json.dumps(source_info, indent=2)+"\n", encoding="utf-8")


def read(name):
    source = json.loads((HERE / "sources.json").read_text())
    raw = gzip.decompress((HERE / f"{name}.csv.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == source[name+"_sha256"]
    return pd.read_csv(io.BytesIO(raw))


def previous():
    old = set()
    for path in EXCLUDED:
        old.update(pd.read_csv(HERE / path, usecols=["TICID"]).TICID)
    assert len(old) == 957
    for path in ECHO:
        old.update(pd.read_csv(HERE / path, usecols=["archive_tic"]).archive_tic)
    return old


def selection():
    q = read("catalogue")
    v = read("pointings")
    assert len(q) == 1228 and q.TICID.is_unique and q.Nfl.sum() == 8695
    assert v.sector.between(3, 96).all() and not v.duplicated(["TICID", "sector"]).any()
    selected = q[(q.Nout >= 5) & (q.Amp_max >= .05) & (q.Dup == 0) & ~q.TICID.isin(previous())]
    stars = selected.set_index("TICID")
    span = pd.read_csv(SYNC / "spans.csv")
    v = v[v.TICID.isin(stars.index) & (v.Tmag <= 14)].merge(
        span[span.use][["Sector", "mid"]], left_on="sector", right_on="Sector", validate="many_to_one")
    out = []
    for tic, group in v.sort_values(["TICID", "sector"]).groupby("TICID"):
        first, last = group.iloc[0], group.iloc[-1]
        gaps = np.minimum(group.mid-first.mid, last.mid-group.mid)
        if gaps.max() < 180.:
            continue
        source = stars.loc[tic]
        for stage, visit in zip("ABC", [first, group.loc[gaps.idxmax()], last], strict=True):
            out.append(dict(TICID=tic, sector=int(visit.sector), stage=stage, Camera=int(visit.Camera),
                            CCD=int(visit.CCD), Nout=int(source.Nout), Nfl=int(source.Nfl),
                            Amp_max=source.Amp_max, Amp_mean=source.Amp_mean, Prot=source.Prot,
                            Tmag=visit.Tmag, mid_btjd=visit.mid, listed=len(group)))
    return pd.DataFrame(out)


def write():
    table = selection()
    table.to_csv(HERE / "selection.csv", index=False, lineterminator="\n")
    with (HERE / "patterns.csv").open("w", encoding="ascii", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["sector", "name"])
        for s in sorted(table.sector.unique()):
            name = (SYNC / f"cache/pattern_{s}.txt").read_text().strip()
            assert f"-s{s:04d}-" in name and "{tic}" in name and name.endswith("-s_lc.fits")
            writer.writerow([s, name])


def check():
    result = selection()
    pd.testing.assert_frame_equal(result, pd.read_csv(HERE / "selection.csv"))
    assert result.TICID.nunique() == 138 and len(result) == 414
    assert result.groupby("TICID").mid_btjd.diff().dropna().min() >= 180.
    print(result.TICID.nunique(), "flare targets and", len(result), "visits")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["rebuild"]:
        compact()
        write()
    elif sys.argv[1:]:
        raise SystemExit("Use select_flares.py [rebuild]")
    check()
