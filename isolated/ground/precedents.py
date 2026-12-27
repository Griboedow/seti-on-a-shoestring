"""Catalog checks that became available after the primary forecast freeze."""

import io
import json
import time
from hashlib import md5
from urllib.parse import urlencode

import numpy as np
import pandas as pd
import requests
from acquire import ROOT, SCR, STARS
from prior import ALIASES, VIZ, get

EMONT = "https://zenodo.org/api/records/24886983"
FILES = ["emont_gold_v1.1_100k.csv.gz", "emont_supplemental_v1.1.csv.gz"]


def master():
    info = json.loads(get("emont", EMONT))
    assert str(info["id"]) == "24886983"
    for name in FILES:
        ref = next(x for x in info["files"] if x["key"] == name)
        path = SCR / name
        if not path.exists():
            time.sleep(2)
            result = requests.get(ref["links"]["self"], timeout=(20, 180))
            result.raise_for_status()
            path.write_bytes(result.content)
        assert "md5:" + md5(path.read_bytes()).hexdigest() == ref["checksum"]
        yield name, pd.read_csv(path, low_memory=False, dtype={"gaia_dr3_id": "string"})


def angle(ra, dec, x, y):
    # Great-circle separation in arcseconds.
    a, b, u, v = (np.deg2rad(t) for t in (ra, dec, x, y))
    h = np.sin((v - b) / 2) ** 2 + np.cos(b) * np.cos(v) * np.sin((u - a) / 2) ** 2
    return np.rad2deg(2 * np.arcsin(np.sqrt(h))) * 3600


def main():
    report, tequila = [], []
    for name, table in master():
        for tic, (ra, dec) in STARS.items():
            separation = angle(ra, dec, table.ra_j2000_deg, table.dec_j2000_deg)
            matched = table.gaia_dr3_id == ALIASES[tic][1]
            row = table.loc[separation.idxmin()]
            report.append(
                {
                    "tic": tic,
                    "catalog": name,
                    "indexed": len(table),
                    "exact_id": matched.sum(),
                    "within_40": (separation <= 40).sum(),
                    "nearest_id": row.emont_id,
                    "arcsec": separation.min(),
                    "reported_period": row.period_days if matched.any() else np.nan,
                    "reported_epoch_hjd": row.epoch_hjd if matched.any() else np.nan,
                    "primary_mag": row.primary_depth_mag if matched.any() else np.nan,
                    "confirmed_bands": int(row.n_bands_confirmed) if matched.any() else np.nan,
                    "ztf_id": row.ztf_survey_id if matched.any() else "",
                    "passband": row.passband if matched.any() else "",
                    "secondary_mag": row.secondary_depth_mag if matched.any() else np.nan,
                    "secondary_phase": row.secondary_phase if matched.any() else np.nan,
                    "url": EMONT,
                }
            )
    liu = "https://content.cld.iop.org/journals/0067-0049/285/1/5/revision1/apjsae6eeet2_mrt.txt"
    data = get("phen2", liu)
    rows = [r for r in data.splitlines() if r[:10].strip().isdigit()]
    assert len(rows) == 20196
    ids = np.array([int(r[:10]) for r in rows])
    x = np.array([float(r[11:20]) for r in rows])
    y = np.array([float(r[21:30]) for r in rows])
    for label, (tic, (ra, dec)) in zip("ab", STARS.items()):
        distance = angle(ra, dec, x, y)
        report.append(
            {
                "tic": tic,
                "catalog": "Liu et al. 2026 Table 2",
                "indexed": len(ids),
                "exact_id": (ids == tic).sum(),
                "within_40": (distance <= 40).sum(),
                "nearest_id": f"TIC {ids[distance.argmin()]}",
                "arcsec": distance.min(),
                "url": liu,
            }
        )
        for tag, catalog in [
            ("teq", "J/A+A/704/A317"),
            ("tan", "J/AJ/170/356"),
            ("kost", "J/ApJS/279/50"),
            ("dr3", "I/358/veb,I/358/vclassre"),
        ]:
            fields = {"-source": catalog, "-c": f"{ra} +{dec}", "-c.rs": 40, "-out.max": 50}
            if tag != "dr3":
                fields["-out.all"] = 1
            url = VIZ + urlencode(fields)
            text = get(tag + (str(tic) if tag == "dr3" else label), url)
            assert "#Table" in text and "#Error" not in text
            if tag == "dr3":
                assert all("#Table\tI_358_" + name + ":" in text for name in ["veb", "vclassre"])
            if tag == "kost":
                for table in [2, 3, 4]:
                    marker = f"#Table\tJ_ApJS_279_50_table{table}:"
                    segment = text.split(marker)[1].split("#Table")[0]
                    rows = [s for s in segment.splitlines() if s.strip() and not s.startswith("#")][
                        3:
                    ]
                    entries = [r.split("\t") for r in rows]
                    report.append(
                        {
                            "tic": tic,
                            "catalog": catalog + "/table" + str(table),
                            "within_40": len(entries),
                            "exact_id": sum(int(r[2]) == tic for r in entries),
                            "arcsec": min([float(r[0]) for r in entries], default=np.nan),
                            "url": url,
                        }
                    )
                continue
            lines = [s for s in text.splitlines() if not s.startswith("#") and s.strip()]
            rows = lines[3:]
            if tag == "teq":
                for record in rows:
                    d = dict(zip(lines[0].split("\t"), record.split("\t")))
                    tequila.append(
                        {
                            "tic": tic,
                            "record": int(d["recno"]),
                            "arcsec": float(d["_r"]),
                            "ra": float(d["RAICRS"]),
                            "dec": float(d["DEICRS"]),
                            "is_systematic": int(d["IsSystematic"]),
                            "sso_contam": int(d["SSOContam"]),
                            "filename": d["FileName"].strip(),
                        }
                    )
            report.append({"tic": tic, "catalog": catalog, "within_40": len(rows), "url": url})
        eb = f"https://tessebs.villanova.edu/{tic}"
        assert "This TESS ID is not in the catalog." in get("eb" + str(tic), eb)
        report.append({"tic": tic, "catalog": "Villanova", "exact_id": 0, "url": eb})
        url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode(
            {"query": f"select toi,tid,pl_orbper from toi where tid={tic}", "format": "csv"}
        )
        count = len(pd.read_csv(io.StringIO(get("ns" + str(tic), url))))
        report.append({"tic": tic, "catalog": "TOI", "exact_id": count, "url": url})
    pd.DataFrame(report).to_csv(ROOT / "prior_matches.csv", index=False)
    pd.DataFrame(tequila).to_csv(ROOT / "tequila.csv", index=False)


if __name__ == "__main__":
    main()
