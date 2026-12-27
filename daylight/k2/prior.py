"""Public catalog context for the single discrepant C17 source."""

import time
from hashlib import sha256
from urllib.parse import urlencode

import numpy as np
import pandas as pd
import requests
from acquire import ROOT, SCR

POS = "204.086025 -13.492256"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"


def run():
    report = []
    for key, sources, radius in [
        ("viz", "B/vsx/vsx,J/ApJS/249/18,I/358/veb,I/355/gaiadr3,IV/38/tic", 40),
        ("rotation", "I/358/vrotmod,I/358/vclassre", 8),
    ]:
        url = VIZ + urlencode(
            {
                "-source": sources,
                "-c": POS,
                "-c.rs": radius,
                "-out.max": radius if radius == 40 else 20,
            }
        )
        file = SCR / key
        if not file.exists():
            time.sleep(2)
            r = requests.get(url, timeout=45)
            r.raise_for_status()
            file.write_bytes(r.content)
        text = file.read_text()
        assert "#Table" in text and "#Error" not in text
        for group in text.split("#Table\t")[1:]:
            name = group.split("#Name: ")[1].splitlines()[0]
            lines = [s for s in group.splitlines()[1:] if s.strip() and not s.startswith("#")]
            rows = lines[3:]
            extra = ""
            if name == "B/vsx/vsx":
                assert "5160214" in rows[0] and "ROT" in rows[0]
                extra = "VSX 5160214 ROT G 13.72 to 13.75"
            if name == "I/358/vclassre":
                assert "SOLAR_LIKE" in rows[0]
                extra = "Gaia DR3 3606801080053005184 SOLAR_LIKE"
            if name == "IV/38/tic":
                assert any("294320020" in line and "13362065-1329320" in line for line in rows)
                extra = "TIC 294320020"
            if name == "I/355/gaiadr3":
                gcol = lines[0].split("\t").index("Gmag")
                points = [line.split("\t") for line in rows]
                center = next(a for a in points if a[2].strip() == "3606801080053005184")
                ra, dec = map(float, center[:2])
                dist = [
                    3600 * np.hypot((float(a[0]) - ra) * np.cos(np.deg2rad(dec)), float(a[1]) - dec)
                    for a in points
                ]
                i = np.argsort(dist)[1]
                extra = f"Nearest neighbor {dist[i]:.2f} arcsec, {float(points[i][gcol]) - float(center[gcol]):.3f} mag fainter"
            report.append(
                {
                    "catalog": name,
                    "radius": radius,
                    "rows": len(rows),
                    "detail": extra,
                    "sha256": sha256(file.read_bytes()).hexdigest(),
                    "url": url,
                }
            )
    pd.DataFrame(report).to_csv(ROOT / "prior.csv", index=False)


if __name__ == "__main__":
    run()
