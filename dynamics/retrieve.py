import time
from datetime import datetime, timezone
from pathlib import Path

import requests
from astropy.time import Time

root = Path(__file__).resolve().parent
cache = root / "raw"
cache.mkdir(exist_ok=True)


def fetch(path, endpoint, params, validator=lambda x: True):
    if path.exists():
        return path.read_text(encoding="utf-8")
    for n in range(3):
        try:
            r = requests.get(endpoint, params=params, timeout=80)
            r.raise_for_status()
            if not validator(r.text):
                raise RuntimeError(r.text[:900])
            path.write_bytes(r.content)
            with (cache / "queries.tsv").open("a", encoding="utf-8") as log:
                print(
                    path.name,
                    datetime.now(timezone.utc).isoformat(),
                    r.url,
                    sep="\t",
                    file=log,
                )
            time.sleep(0.45)
            return r.text
        except Exception as exc:
            if n == 2:
                raise exc
            print(exc)
            time.sleep(2**n)


def get_lines(file="2006RH120.rwo"):
    content = fetch(
        cache / file,
        "https://neo.ssa.esa.int/PSDB-portlet/download",
        {"file": file},
        lambda s: "END_OF_HEADER" in s,
    )
    obs = []
    for l in content.splitlines():
        if l.startswith("!") or l[14:15] != "O":
            continue
        jd = Time(l[20:30].replace(" ", "-"), format="iso", scale="utc").jd + float(
            l[30:42]
        )
        h, m, s = map(float, l[53:65].split())
        ra = 15 * (h + m / 60 + s / 3600)
        d, m, s = map(float, l[107:118].split())
        dec = (d + m / 60 + s / 3600) * (-1 if l[106] == "-" else 1)
        obs.append(
            dict(
                jd=jd,
                station=l[183:186],
                ra=ra,
                dec=dec,
                sig_ra=float(l[76:85]),
                sig_dec=float(l[129:138]),
                bias_ra=float(l[88:96]),
                bias_dec=float(l[141:149]),
                esa_ra=float(l[96:105]),
                esa_dec=float(l[149:158]),
                esa_used=int(l[197]),
            )
        )
    return obs


def horizon(name, **kwargs):
    pars = {
        "format": "text",
        "COMMAND": "'2006 RH120;'",
        "CSV_FORMAT": "YES",
        "OBJ_DATA": "YES",
    }
    pars.update(kwargs)
    path = cache / (name + ".txt")
    return fetch(
        path, "https://ssd.jpl.nasa.gov/api/horizons.api", pars, lambda t: "$$SOE" in t
    )


def obs_ephem(obs):
    stations = sorted(set(o["station"] for o in obs))
    for station in stations:
        sub = [o for o in obs if o["station"] == station]
        tle = " ".join(f"{o['jd']:.9f}" for o in sub)
        t = horizon(
            "obs_" + station,
            CENTER="'" + station + "@399'",
            EPHEM_TYPE="OBSERVER",
            TLIST="'" + tle + "'",
            QUANTITIES="'1,20'",
            ANG_FORMAT="DEG",
            TIME_DIGITS="FRACSEC",
            EXTRA_PREC="YES",
            CAL_FORMAT="JD",
        )
        yield t


def vector_ephem():
    for name, cmd in [("asteroid", "2006 RH120;"), ("moon", "301"), ("sun", "10")]:
        t = horizon(
            "geo_" + name,
            COMMAND="'" + cmd + "'",
            CENTER="'500@399'",
            EPHEM_TYPE="VECTORS",
            START_TIME="'2006-09-10'",
            STOP_TIME="'2007-06-24'",
            STEP_SIZE="'3 h'",
            REF_PLANE="FRAME",
            OUT_UNITS="KM-S",
            VEC_TABLE="2",
            VEC_CORR="NONE",
            VEC_LABELS="NO",
        )
        print(name, len(t))
