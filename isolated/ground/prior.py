"""Repeat the alias and variable-star catalog checks without looking at event times."""

import json
import time
from urllib.parse import urlencode

import numpy as np
import pandas as pd
import requests
from acquire import ROOT, SCR, STARS

CATS = ["J/ApJS/249/18", "B/vsx/vsx", "II/366", "J/AJ/156/241", "I/355/gaiadr3"]
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
COLUMNS = "Source,RA_ICRS,DE_ICRS,Gmag,pmRA,pmDE,RUWE,VarFlag"
ALIASES = {
    256299188: [
        "TIC 256299188",
        "2258964167029150208",
        "2MASS J18260758+6822233",
        "190042765316108539",
    ],
    229944268: [
        "TIC 229944268",
        "2251955536316460160",
        "2MASS J19130595+6135546",
        "181912882748388954",
    ],
}


def get(path, url):
    p = SCR / path
    if not p.exists():
        time.sleep(1.0)
        r = requests.get(url, timeout=(15, 35))
        r.raise_for_status()
        p.write_bytes(r.content)
    return p.read_text()


def catalogs():
    report, near = [], []
    for label, (tic, (ra, dec)) in zip("ab", STARS.items()):
        for j, catalog in enumerate(CATS):
            gaia = j == 4
            params = {"-source": catalog, "-c": f"{ra} +{dec}", "-c.rs": 55 if gaia else 40}
            if gaia:
                params["-out"] = COLUMNS
            params["-out.max"] = 150 if gaia else 20
            url = VIZ + urlencode(params)
            path = f"gaia_{tic}" if gaia else f"v{j}{label}"
            raw = get(path, url)
            assert "#Table" in raw and "rs=" in raw
            lines = [row for row in raw.splitlines() if row.strip() and not row.startswith("#")]
            rows = [r.split("\t") for r in lines[3:]]
            report.append({"tic": tic, "source": catalog, "rows": len(rows), "url": url})
            if gaia:
                for fields in rows:
                    s, x, y, g, *_other = fields
                    offset = 3600 * np.hypot(
                        (float(x) - ra) * np.cos(np.deg2rad(dec)), float(y) - dec
                    )
                    near.append(
                        {
                            "tic": tic,
                            "source": s,
                            "ra": float(x),
                            "dec": float(y),
                            "G": g.strip(),
                            "arcsec": offset,
                        }
                    )
        for j, name in enumerate(ALIASES[tic]):
            url = "https://api.openalex.org/works?" + urlencode(
                {"search": f'"{name}"', "per_page": 5}
            )
            hits = json.loads(get(f"open{j}{label}", url))["meta"]["count"]
            report.append({"tic": tic, "source": name, "rows": hits, "url": url})
        rounded = {256299188: "40.966", 229944268: "22.463"}[tic]
        for j, q in enumerate(
            [f'"{tic}" "{rounded}"', f'"TIC {tic}" eclipsing binary ZTF', f'"TIC {tic}" TESS']
        ):
            url = "https://api.openalex.org/works?" + urlencode({"search": q, "per_page": 5})
            hits = json.loads(get(f"per{tic}_{j}", url))["meta"]["count"]
            report.append({"tic": tic, "source": q, "rows": hits, "url": url})
    pd.DataFrame(report).to_csv(ROOT / "catalogs.csv", index=False)
    d = pd.DataFrame(near).sort_values(["tic", "arcsec"])
    d.to_csv(ROOT / "neighbors.csv", index=False)
    print(d.groupby("tic").head(3).to_string(index=False))


if __name__ == "__main__":
    catalogs()
