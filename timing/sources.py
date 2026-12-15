"""Load measured transit times. Reuse shared KOI and ephemeris snapshots in place."""

import gzip
import hashlib
import io
import json
import sys
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SHARED = ROOT.parent / "transits"
SERVICE = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def shared_path(name):
    for folder in (SHARED, ROOT / "scratch"):
        if (folder / name).exists():
            return folder / name
    raise FileNotFoundError(f"Run sources.py to fetch {name}")


TABLES = {
    3: "KOI,N,tn,O-C,e_O-C,Out,Over",
    5: "KOI,Model,Per2,Amp",
    8: "KOIi,KOIo,Per1,Per2,Res,Perj",
}


def read_table(path):
    with gzip.open(path, "rt") as f:
        keep = "".join(line for line in f if not line.startswith("#") and line.strip())
    return pd.read_csv(
        io.StringIO(keep), sep="\t", skipinitialspace=True, skiprows=[1, 2]
    )


def fetch():
    manifest = []
    for number, cols in TABLES.items():
        path = ROOT / f"table{number}.tsv.gz"
        p = {
            "-source": f"J/ApJS/225/9/table{number}",
            "-out.max": "unlimited",
            "-out": cols,
        }
        url = requests.Request("GET", SERVICE, params=p).prepare().url
        if not path.exists() or "--download" in sys.argv:
            response = requests.get(url, timeout=180)
            response.raise_for_status()
            raw = response.content
            assert b"#ERROR" not in raw and b"#Column" in raw
            path.write_bytes(gzip.compress(raw, mtime=0))
        data = gzip.decompress(path.read_bytes())
        manifest.append(
            {
                "file": path.name,
                "url": url,
                "sha256_raw": hashlib.sha256(data).hexdigest(),
                "rows": len(read_table(path)),
            }
        )
    for spec in json.loads((SHARED / "manifest.json").read_text()):
        if spec["file"] in ("timing.tsv.gz", "koi.csv.gz"):
            if not (SHARED / spec["file"]).exists():
                scratch = ROOT / "scratch"
                scratch.mkdir(exist_ok=True)
                path = scratch / spec["file"]
                if not path.exists() or "--download" in sys.argv:
                    answer = requests.get(spec["url"], timeout=150)
                    answer.raise_for_status()
                    assert (
                        len(answer.content) > 90000 and b"#ERROR" not in answer.content
                    )
                    path.write_bytes(gzip.compress(answer.content, mtime=0))
            digest = hashlib.sha256(
                gzip.decompress(shared_path(spec["file"]).read_bytes())
            ).hexdigest()
            if digest != spec["sha256_uncompressed"]:
                print("Source has changed, compare rows and metadata for", spec["file"])
            manifest.append(
                {
                    "file": "../transits/" + spec["file"],
                    "url": spec["url"],
                    "sha256_raw": digest,
                }
            )
    (ROOT / "sources.json").write_text(json.dumps(manifest, indent=2) + "\n")


def tables():
    e = read_table(ROOT / "table3.tsv.gz").rename(columns={"O-C": "oc", "e_O-C": "err"})
    assert len(e) == 295187 and not e.duplicated(["KOI", "N"]).any()
    k = pd.read_csv(shared_path("koi.csv.gz"))
    k["KOI"] = k.kepoi_name.str[1:].astype(float)
    m = (
        read_table(shared_path("timing.tsv.gz"))
        .merge(k, on="KOI", how="left", validate="1:1")
        .set_index("KOI")
    )
    m["long_ttv"] = m.index.isin(read_table(ROOT / "table5.tsv.gz").KOI)
    pairs = read_table(ROOT / "table8.tsv.gz")
    m["resonant_pair"] = m.index.isin(set(pairs.KOIi) | set(pairs.KOIo))
    return e, m


if __name__ == "__main__":
    fetch()
