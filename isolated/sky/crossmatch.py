"""Names, variability flags and nearby objects for the ten Gaia positions."""

import hashlib
import json
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
MAST = "https://mast.stsci.edu/api/v0/invoke"
VIZIER = "https://vizier.idia.ac.za/viz-bin/asu-tsv"


def retrieve(r, w):
    tic = w / "scratch" / f"tic{r.source_id}.json"
    viz = w / "scratch" / f"{r.source_id}.tsv"
    if not tic.exists():
        query = {
            "service": "Mast.Catalogs.Tic.Cone",
            "format": "json",
            "params": {"ra": r.ra, "dec": r.dec, "radius": 38 / 3600},
            "pagesize": 500,
            "page": 1,
        }
        a = requests.post(MAST, data={"request": json.dumps(query)}, timeout=90)
        a.raise_for_status()
        assert a.json()["status"] == "COMPLETE"
        tic.write_bytes(a.content)
        time.sleep(2)
    if not viz.exists():
        params = {
            "-source": "B/vsx/vsx,IV/38/tic,II/366/catalog,II/365/varisumm,I/355/gaiadr3",
            "-c": f"{r.ra:.9f} {r.dec:+.9f}",
            "-c.rs": 35,
            "-out.add": "_r",
            "-out.max": 50,
            "-sort": "_r",
        }
        a = requests.get(VIZIER, params=params, timeout=90)
        a.raise_for_status()
        assert "#Table\tI_355_gaiadr3:" in a.text
        viz.write_bytes(a.content)
        time.sleep(2)
    return tic, viz


def table(text, k):
    frag = text.split("#Table\t" + k + ":")[1].split("#Table\t")[0]
    rows = [l.split("\t") for l in frag.splitlines() if l.strip() and not l.startswith("#")]
    return [dict(zip(rows[0], map(str.strip, z))) for z in rows[3:]]


def run():
    names = []
    neighbors = []
    for w in [ROOT, ROOT.parent / "january", ROOT.parent / "gaia"]:
        for r in pd.read_csv(w / "ranked.csv").itertuples():
            tic, viz = retrieve(r, w)
            a = json.loads(tic.read_bytes())
            assert a["status"] == "COMPLETE" and len(a["data"]) < 500
            d = sorted(a["data"], key=lambda t: t["dstArcSec"])
            t = d[0]
            text = viz.read_text()
            g = table(text, "I_355_gaiadr3")[0]
            vsx = table(text, "B_vsx_vsx")
            assert float(g["_r"]) < 0.1 and int(g["Source"]) == int(t["GAIA"]) == r.source_id
            q = next(k for k in text.splitlines() if k.startswith("#INFO\trequest=")).split("\t")[1]
            names.append(
                {
                    "sample": w.name,
                    "source_id": r.source_id,
                    "tic": t["ID"],
                    "Tmag": t["Tmag"],
                    "tic_arcsec": t["dstArcSec"],
                    "DR3": g["Source"],
                    "DR3_arcsec": g["_r"],
                    "NSS": g["NSS"],
                    "twomass": g["2MASS"],
                    "PS1": g["PS1"],
                    "vsx_35": len(vsx),
                    "query": q[8:],
                    "vizier_sha256": hashlib.sha256(viz.read_bytes()).hexdigest(),
                    "mast_sha256": hashlib.sha256(tic.read_bytes()).hexdigest(),
                }
            )
            for u in d:
                neighbors.append(
                    {
                        "target": r.source_id,
                        "tic": u["ID"],
                        "gaia": u["GAIA"],
                        "ra": u["ra"],
                        "dec": u["dec"],
                        "Tmag": u["Tmag"],
                        "arcsec": u["dstArcSec"],
                    }
                )
    a = pd.DataFrame(names)
    a.to_csv(ROOT / "names.csv", index=False)
    pd.DataFrame(neighbors).to_csv(ROOT / "tic.csv", index=False)
    print(a[["source_id", "tic", "NSS", "twomass", "vsx_35"]].to_string(index=False))


if __name__ == "__main__":
    run()
