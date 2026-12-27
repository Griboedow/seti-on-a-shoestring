"""Descriptive sky context. No cuts here."""

import sys
import time

import numpy as np
import pandas as pd
import requests
from acquire import PRIOR, ROOT, SCR
from reduce import RAD, xyz
from search import write

sys.path.insert(0, str(PRIOR))
import neighbors

neighbors.SCR = SCR

CATALOGS = "IV/38/tic,B/vsx/vsx,I/358/veb,I/358/vclassre,II/366/catv2021,J/A+A/704/A317,J/ApJS/279/50/table2,J/ApJ/912/123/table2"


def variables(rank):
    path = SCR / f"alias{rank}"
    if not path.exists():
        return []
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("#Name: "):
            table = line.split()[-1]
        elif line.startswith("_r"):
            fields = line.split("\t")
        elif (
            line.strip()
            and line.strip()[0].isdigit()
            and table in ["B/vsx/vsx", "I/358/veb", "I/358/vclassre", "II/366/catv2021"]
        ):
            values = dict(zip(fields, (x.strip() for x in line.split("\t"))))
            period = values.get("Period") or values.get("Per") or ""
            if "Freq" in values:
                period = 1 / float(values["Freq"])
            rows.append(
                {
                    "rank": rank,
                    "table": table,
                    "arcsec": float(values["_r"]),
                    "name": values.get("Name")
                    or values.get("Source")
                    or values.get("ASASSN-V"),
                    "kind": values.get("Type")
                    or values.get("Class")
                    or values.get("ModelType"),
                    "period": period,
                }
            )
    return rows


def summary():
    write(
        pd.DataFrame([row for rank in range(1, 8) for row in variables(rank)]),
        "variables",
    )


def main():
    n = pd.concat(
        [pd.read_csv(ROOT / k) for k in ("nominations.csv", "short_nominations.csv")],
        ignore_index=True,
    )
    all_stars = []
    with requests.Session() as session:
        for r in n.itertuples(index=False):
            stars = neighbors.vizier(session, r)
            stars["rank"] = r.rank
            stars["arcsec"] = (
                np.linalg.norm(xyz(stars.ra, stars.dec) - xyz(r.ra, r.dec), axis=1)
                / RAD
            )
            stars = stars.sort_values("arcsec")
            print(r.rank, stars.iloc[0].to_dict(), flush=True)
            all_stars.append(stars)
    write(pd.concat(all_stars, ignore_index=True), "gaia")
    with requests.Session() as session:
        for r in n.itertuples(index=False):
            dest = SCR / f"alias{r.rank}"
            params = {
                "-source": CATALOGS,
                "-c": f"{r.ra:.8f} {r.dec:+.8f}",
                "-c.rs": 40,
                "-out.max": 50,
                "-out.add": "_r",
            }
            if not dest.exists():
                time.sleep(2.0)
                reply = session.get(
                    "https://vizier.idia.ac.za/viz-bin/asu-tsv",
                    params=params,
                    timeout=70,
                )
                reply.raise_for_status()
                dest.write_text(reply.text)
            print(
                r.rank,
                [
                    t
                    for t in dest.read_text().splitlines()
                    if t.startswith(("#Name", "#INFO\tError"))
                ],
                flush=True,
            )


if __name__ == "__main__":
    main()
    summary()
