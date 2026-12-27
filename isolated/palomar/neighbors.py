"""Catalog context only. No changes to the frozen sample or its decisions."""

import io
import time

import numpy as np
import pandas as pd
import requests
from inventory import ROOT, SCR, xyz

ESA = "https://gea.esac.esa.int/tap-server/tap/sync"


def esa(session, nom):
    key = SCR / f"gaia_{nom.rank}.csv"
    if not key.exists():
        clause = (
            f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{nom.ra:.8f},{nom.dec:.8f},"
            f"{47 / 3600:.10f}))"
        )
        sql = (
            "SELECT TOP 5000 source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,"
            "phot_rp_mean_mag,phot_variable_flag FROM gaiadr3.gaia_source "
            f"WHERE ({clause})"
        )
        params = {"request": "doQuery", "lang": "adql", "format": "csv", "query": sql}
        for wait in (9, 75, 180):
            time.sleep(wait)
            try:
                reply = session.get(ESA, params=params, timeout=(20, 85))
                reply.raise_for_status()
                table = pd.read_csv(io.StringIO(reply.text), dtype={"source_id": str})
                assert "ra" in table and len(table) < 5000
                key.write_text(reply.text)
                break
            except requests.RequestException as exc:
                status = getattr(getattr(exc, "response", None), "status_code", 0)
                print("Request interrupted", nom.rank, status, flush=True)
                if wait == 180 or (status and status < 500):
                    raise
    d = pd.read_csv(key, dtype={"source_id": str})
    d["archive"] = "ESA"
    return d


def vizier(session, nom):
    key = SCR / f"vizgaia{nom.rank}.tsv"
    url = "https://vizier.idia.ac.za/viz-bin/asu-tsv"
    args = {
        "-source": "I/355/gaiadr3",
        "-c": f"{nom.ra:.8f} {nom.dec:+.8f}",
        "-c.rs": 47,
        "-out.max": 5000,
        "-out": "Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,RPmag,VarFlag",
    }
    if not key.exists():
        for wait in (5, 45, 100):
            time.sleep(wait)
            try:
                reply = session.get(url, params=args, timeout=(15, 75))
                reply.raise_for_status()
                assert "#Name: I/355/gaiadr3" in reply.text
                key.write_text(reply.text)
                break
            except requests.RequestException as exc:
                status = getattr(getattr(exc, "response", None), "status_code", 0)
                if wait == 100 or (status and status < 500):
                    raise
    fields = [
        "source_id",
        "ra",
        "dec",
        "pmra",
        "pmdec",
        "phot_g_mean_mag",
        "phot_rp_mean_mag",
        "phot_variable_flag",
    ]
    lines = [
        line for line in key.read_text().splitlines() if line.strip() and not line.startswith("#")
    ]
    assert lines[0].split("\t") == args["-out"].split(",")
    d = pd.DataFrame(
        [[part.strip() for part in line.split("\t")] for line in lines[3:]], columns=fields
    )
    for k in fields[1:-1]:
        d[k] = pd.to_numeric(d[k], errors="coerce")
    d["archive"] = "VizieR"
    return d


def catalog(session, nom):
    # The first five completed cones were obtained directly from ESA. Use
    # the VizieR copy of the same catalog after repeated HTTP 503 responses.
    d = esa(session, nom) if nom.rank in [1, 2, 3, 4, 12] else vizier(session, nom)
    d = d.drop(columns="phot_variable_flag")

    d["rank"] = nom.rank
    direction = xyz(nom.ra, nom.dec)[0]
    dist = np.linalg.norm(xyz(d.ra, d.dec) - direction, axis=1)
    d["arcsec"] = 2 * np.rad2deg(np.arcsin(dist / 2)) * 3600
    assert (d.arcsec <= 47.01).all()
    print("Gaia", nom.rank, len(d), round(d.arcsec.min(), 3), flush=True)
    return d.sort_values("arcsec")


def main():
    n = pd.read_csv(ROOT / "nominations.csv")
    with requests.Session() as session:
        frames = [catalog(session, row) for row in n[n.primary].itertuples(index=False)]
    full = pd.concat(frames, ignore_index=True)
    full.to_csv(ROOT / "gaia.csv", index=False, float_format="%.14g")


if __name__ == "__main__":
    main()
