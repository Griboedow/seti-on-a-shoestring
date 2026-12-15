"""Fetch the common JPL trajectory and perturber vectors for the forward model."""

import csv
import time
from pathlib import Path

import numpy as np
import requests

ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT / "scratch"
SCRATCH.mkdir(exist_ok=True)
URL = "https://ssd.jpl.nasa.gov/api/horizons.api"
BODIES = {
    "target": "2013 XY20;",
    "earth": "399",
    "moon": "301",
    "venus": "299",
    "mars": "4",
    "jupiter": "5",
    "saturn": "6",
    "mercury": "199",
}


def load_raw(name, **parameters):
    path = SCRATCH / (name + ".txt")
    if not path.exists():
        r = requests.get(
            URL,
            params={"format": "text", "CSV_FORMAT": "YES", **parameters},
            timeout=90,
        )
        r.raise_for_status()
        if "$$SOE" not in r.text:
            raise ValueError(r.text[:200])
        path.write_bytes(r.content)
        time.sleep(0.5)
    t = path.read_text(encoding="utf-8")
    if parameters["COMMAND"] == "'2013 XY20;'" and "JPL#25" not in t:
        raise ValueError(
            "The reference trajectory has changed. Use the supplied projection matrices for solution 25."
        )
    if parameters["COMMAND"] == "'2020 FJ4;'" and "JPL#3," not in t:
        raise ValueError(
            "The reference trajectory has changed. Use the supplied projection matrix for 2020 FJ4 solution 3."
        )
    return list(csv.reader(t.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()))


def get_vectors():
    vectors = {}
    for name, obj in BODIES.items():
        data = load_raw(
            "vec_" + name,
            COMMAND="'" + obj + "'",
            CENTER="'500@10'",
            EPHEM_TYPE="VECTORS",
            START_TIME="'2013-09-01'",
            STOP_TIME="'2020-03-26'",
            STEP_SIZE="'1 d'",
            REF_PLANE="FRAME",
            OUT_UNITS="KM-S",
            VEC_TABLE="2",
            VEC_CORR="NONE",
            VEC_LABELS="NO",
        )
        tab = np.array([[r[0], *r[2:8]] for r in data], float)
        print(name, len(tab))
        vectors[name] = tab
    return vectors


if __name__ == "__main__":
    get_vectors()
