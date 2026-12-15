"""Archive access for passband calculations. Raw files stay in the local scratch area."""

import hashlib
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True, parents=True)
PARENT = ROOT.parent
PHX = "https://phoenix.astro.physik.uni-goettingen.de/data/v3.0/SpecIntFITS/Z-0.0/"
TESS = "https://heasarc.gsfc.nasa.gov/docs/tess/data/tess-response-function-v2.0.csv"
WISE = "https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/RSR-W2.txt"
GAIA = "https://gea.esac.esa.int/data-server/data"
DA = "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/Table_DA"
EDR3 = (
    "https://www.cosmos.esa.int/documents/29201/4226701/GaiaEDR3_passbands_zeropoints.zip/"
    "b03ab6ac-8b02-9850-7586-7dd7cdbc84c9?t=1603980987171"
)
XP = {
    "ID": "1005873614080407296",
    "RELEASE": "Gaia DR3",
    "DATA_STRUCTURE": "DATAMODEL_STANDARD",
    "FORMAT": "votable",
    "RETRIEVAL_TYPE": "XP_SAMPLED",
    "USE_ZIP_ALWAYS": "true",
}
ATMOS = [(3200, 5.0), (3100, 5.0), (3300, 5.0), (3200, 4.5), (3200, 5.5)]


def get(name, url, params=None, shared=(), signature=None):
    f = SCR / name
    if not f.exists():
        for other in shared:
            path = PARENT / other
            if path.exists():
                f.write_bytes(path.read_bytes())
                break
    if not f.exists():
        for pause in [0.0, 12.0, 45.0]:
            time.sleep(pause)
            try:
                reply = requests.get(url, params=params, timeout=(20, 150))
                reply.raise_for_status()
                if signature and not reply.content.startswith(signature):
                    raise ValueError(f"Unexpected response for {name}")
                if name.startswith("lte") and len(reply.content) < 30_000_000:
                    raise ValueError(f"Incomplete PHOENIX grid file {name}")
                f.write_bytes(reply.content)
                break
            except (ValueError, requests.RequestException) as exc:
                print(str(exc)[:180], flush=True)
                if pause == 45.0:
                    raise
        time.sleep(2.0)
    payload = f.read_bytes()
    if signature:
        assert payload.startswith(signature)
    print(name, len(payload), flush=True)
    return {
        "name": name,
        "url": requests.Request("GET", url, params=params).prepare().url,
        "bytes": len(payload),
        "sha256": hashlib.sha256(payload).hexdigest(),
    }


def name_at(t, g):
    return f"lte{t:05d}-{g:.2f}-0.0.PHOENIX-ACES-AGSS-COND-2011-SpecInt.fits"


def main():
    rows = []
    for t, g in ATMOS:
        name = name_at(t, g)
        rows.append(get(name, PHX + name, signature=b"SIMPLE"))
    rows.append(get("tess.csv", TESS, signature=b"# TESS"))
    rows.append(
        get(
            "RSR-W2.txt",
            WISE,
            shared=["ring/cache/RSR-W2.txt", "infrared/data/RSR-W2.txt"],
            signature=b"#",
        )
    )
    rows.append(
        get("e3.zip", EDR3, shared=["photocentre/scratch/e3.zip"], signature=b"PK")
    )
    rows.append(get("Table_DA", DA, shared=["photocentre/scratch/Table_DA"]))
    rows.append(get("xpdr3.zip", GAIA, params=XP, signature=b"PK"))
    pd.DataFrame(rows).to_csv(ROOT / "models.csv", index=False, lineterminator="\n")


if __name__ == "__main__":
    main()
