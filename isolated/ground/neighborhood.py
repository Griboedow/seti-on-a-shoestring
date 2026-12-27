"""Cross-check positions AND neighboring identifiers against published catalogs."""

import time
from bisect import bisect_left
from hashlib import sha256
from io import BytesIO, StringIO
from urllib.parse import urlencode
from zipfile import ZipFile

import pandas as pd
import requests
from acquire import ROOT, SCR, STARS
from precedents import angle
from prior import VIZ, get

JOURNAL = "https://content.cld.iop.org/journals/"
TABLES = {
    "roth": "0067-0049/284/1/19/revision1/apjsae5b6ct1_mrt.txt",
    "roth2": "0067-0049/284/1/19/revision1/apjsae5b6ct2_mrt.txt",
    "phen2": "0067-0049/285/1/5/revision1/apjsae6eeet2_mrt.txt",
    "liu_erratum": "0067-0049/287/2/88/revision2/apjsaebf96t2_mrt.txt",
    "odd": "0004-637X/1006/1/112/revision1/apjae82f4t1_mrt.txt",
}
ZEN = {
    19661443: ["nsfp09_table", "vet_table", "val_table", "val_rp8_table"],
    24440416: ["occulta_candidates", "occulta_detections"],
    25313322: ["NewVar_AF50w_R7"],
    25621960: ["tess_pairs_v1"],
    25226268: ["ephemerides", "already_published"],
    25597508: ["triples_catalog"],
    25601534: ["xndanius/star-discovery-catalogue-v13.zip"],
}
VIZIER = [
    "IV/38/tic",
    (
        "J/A+A/652/A120/eb-cat,J/A+A/674/A22/catalog,J/A+A/691/A242/obaf-eb1,J/AJ/155/39/Variables,"
        "J/AJ/155/39/table6,J/AJ/156/234/table4,J/AJ/167/192/table3"
    ),
    (
        "J/ApJ/912/123/table2,J/ApJS/237/28/table2,J/ApJS/240/16/table4,J/ApJS/254/39/table2,"
        "J/ApJS/255/1/table1,J/ApJS/258/16/tess-ebs,J/ApJS/276/57/table5,J/ApJS/277/51/table2,"
        "J/ApJS/278/47/table1"
    ),
    (
        "J/MNRAS/469/3688/table4,J/MNRAS/488/4905/table2,J/MNRAS/503/3975/catalog,"
        "J/MNRAS/522/29/table3,J/MNRAS/522/29/table2"
    ),
]


def cones():
    members, checks = [], []
    for tic, (ra, dec) in STARS.items():
        for j, cats in enumerate(VIZIER):
            fields = {"-source": cats, "-c": f"{ra} +{dec}", "-c.rs": 40, "-out.max": 150}
            if j == 0:
                fields["-out"] = "TIC,RAJ2000,DEJ2000,Tmag"
            url = VIZ + urlencode(fields)
            full = get(f"sides{tic}_{j}", url)
            groups = full.split("#Table\t")[1:]
            assert "#Error" not in full and len(groups) == len(cats.split(","))
            for part in groups:
                name = part.split("#Name: ")[1].splitlines()[0]
                data = [s for s in part.splitlines()[1:] if s.strip() and not s.startswith("#")][3:]
                checks.append({"tic": tic, "catalog": name, "hits": len(data), "url": url})
                if j == 0:
                    for row in data:
                        tt, x, y, m = row.split("\t")
                        members.append(
                            {
                                "tic": tic,
                                "id": int(tt),
                                "ra": float(x),
                                "dec": float(y),
                                "arcsec": angle(ra, dec, float(x), float(y)),
                                "tmag": float(m),
                            }
                        )
    d = pd.DataFrame(members).sort_values(["tic", "arcsec"])
    planet_checks(d)
    pd.DataFrame(checks).to_csv(ROOT / "cone_checks.csv", index=False)
    return d


def planet_checks(ids):
    # Independent TIC-to-Gaia identification and TOI lookup on all neighbors.
    labels = ",".join(map(str, sorted(ids.id)))
    url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode(
        {"query": f"select toi,tid,pl_orbper from toi where tid in ({labels})", "format": "csv"}
    )
    raw = get("toi_near", url)
    toi = pd.read_csv(StringIO(raw))
    ids["archive_toi"] = ids.id.isin(toi.tid)
    queries = [
        {
            "targets": "all",
            "archive": "NASA TOI",
            "url": url,
            "sha256": sha256(raw.encode()).hexdigest(),
        }
    ]
    mappings = []
    for tic in STARS:
        address = (
            f"https://exofop.ipac.caltech.edu/tess/download_nearbytarget.php?id={tic}&output=csv"
        )
        catalog = get("exofop_near" + str(tic), address)
        frame = pd.read_csv(StringIO(catalog), dtype={"Gaia DR3": str})
        select = frame[frame["Separation (arcsec)"] <= 40].set_index("TIC ID")
        assert set(select.index) == set(ids[ids.tic == tic].id)
        mappings.append(select[["Gaia DR3", "TOI"]])
        queries.append(
            {
                "targets": tic,
                "archive": "ExoFOP",
                "url": address,
                "sha256": sha256(catalog.encode()).hexdigest(),
            }
        )
    lookup = pd.concat(mappings)
    ids["gaia_dr3"] = ids.id.map(lookup["Gaia DR3"])
    ids["exofop_toi"] = ids.id.map(lookup["TOI"]).notna()
    ids.to_csv(ROOT / "tic_neighbors.csv", index=False)
    pd.DataFrame(queries).to_csv(ROOT / "planet_checks.csv", index=False)


def read_tables():
    for key, suffix in TABLES.items():
        url = JOURNAL + suffix
        lines = get(key, url).splitlines()
        sha = sha256((SCR / key).read_bytes()).hexdigest()
        if key.startswith("roth"):
            data = [r for r in lines if r[:19].strip().isdigit()]
            d = pd.DataFrame(
                {
                    "gaia": [r[:19].strip() for r in data],
                    "tic": [r[20:30].strip() for r in data],
                    "sector": [int(r[31:33]) for r in data],
                }
            )
            assert set(d.sector) == set(range(1, 14))
            if key == "roth":
                assert {"150322220", "150322222"}.issubset(set(d.tic))
                d["ra"] = pd.to_numeric([r[438:458].strip() for r in data], errors="coerce")
                d["dec"] = pd.to_numeric([r[459:479].strip() for r in data], errors="coerce")
        elif key == "odd":
            d = pd.read_fwf(
                SCR / key,
                skiprows=23,
                colspecs=[(0, 9), (10, 38), (39, 49), (50, 60)],
                names=["tic", "gaia", "ra", "dec"],
                dtype=str,
            )
            d.gaia = d.gaia.str.replace("Gaia DR3 ", "", regex=False)
        else:
            data = [r for r in lines if r[:10].strip().isdigit()]
            d = pd.DataFrame(
                {
                    "tic": [r[:10].strip() for r in data],
                    "ra": [float(r[11:20]) for r in data],
                    "dec": [float(r[21:30]) for r in data],
                }
            )
        yield key, d, url, sha
    for record, items in ZEN.items():
        for key in items:
            source = key if key.endswith(".zip") else key + ".csv"
            dest = SCR / source.split("/")[-1]
            url = f"https://zenodo.org/api/records/{record}/files/{source}/content"
            if not dest.exists():
                time.sleep(2.0)
                response = requests.get(url, timeout=(20, 90))
                response.raise_for_status()
                dest.write_bytes(response.content)
            sha = sha256(dest.read_bytes()).hexdigest()
            if key.endswith(".zip"):
                with ZipFile(dest) as z:
                    for member in z.namelist():
                        if member.endswith(".csv"):
                            d = pd.read_csv(BytesIO(z.read(member)), dtype=str)
                            yield member.split("/")[-1], d, url, sha
            else:
                d = pd.read_csv(dest, dtype=str, comment="#" if key.startswith("NewVar") else None)
                yield key, d, url, sha


def audit():
    ids = cones()
    gaia = pd.read_csv(ROOT / "neighbors.csv")
    summaries, proofs = [], []
    for key, d, url, sha in read_tables():
        d.columns = d.columns.str.strip().str.lower()
        d = d.rename(
            columns={
                "ticid": "tic",
                "ra_deg": "ra",
                "dec_deg": "dec",
                "ra_j2000": "ra",
                "dec_j2000": "dec",
                "gaia_dr3": "gaia",
                "gaia_dr3_source_id": "gaia",
                "gaia_dr4_source_id": "gaia",
            }
        )
        if "catalogue" in d.columns:
            d["tic"] = d.id.where(d.catalogue == "TIC")
            d["gaia"] = d.id.where(d.catalogue.str.contains("Gaia", case=False))
        for tic, (ra, dec) in STARS.items():
            near = {
                "tic": set(ids[ids.tic == tic].id),
                "gaia": set(gaia[(gaia.tic == tic) & (gaia.arcsec <= 40)].source),
            }
            out = {"tic": tic, "table": key, "rows": len(d), "sha256": sha, "url": url}
            for col in ["tic", "gaia"]:
                if col not in d:
                    continue
                labels = (
                    d[col].dropna().astype(str).str.strip().str.replace("TIC ", "", regex=False)
                )
                all_ids = sorted({int(k) for k in labels if k.isdigit()})
                if not all_ids:
                    continue
                out[col + "_matches"] = len(set(all_ids) & near[col])
                if key.startswith("roth"):
                    for number in sorted(near[col]):
                        index = bisect_left(all_ids, number)
                        proofs.append(
                            {
                                "tic": tic,
                                "table": key,
                                "kind": col,
                                "query": number,
                                "count": len(all_ids),
                                "index": index,
                                "lower": all_ids[index - 1] if index else 0,
                                "upper": all_ids[index] if index < len(all_ids) else 0,
                            }
                        )
            if "ra" in d:
                x, y = (pd.to_numeric(d[c], errors="coerce").dropna() for c in ("ra", "dec"))
                valid = x.index.intersection(y.index)
                r = angle(ra, dec, x.loc[valid], y.loc[valid])
                out.update(with_coords=len(r), nearest_arcsec=r.min(), within_40=(r <= 40).sum())
            summaries.append(out)
    result = pd.DataFrame(summaries)
    result.to_csv(ROOT / "neighborhood.csv", index=False)
    pd.DataFrame(proofs).to_csv(ROOT / "t16_brackets.csv", index=False)
    print(result.drop(columns=["sha256", "url"]).round(2).to_string(index=False))


if __name__ == "__main__":
    audit()
