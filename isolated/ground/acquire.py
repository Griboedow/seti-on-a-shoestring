"""Public ZTF g and r archive cones. No ephemerides supplied."""

import time
from hashlib import sha256
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
STARS = {256299188: (276.53165599, 68.37312987), 229944268: (288.27479049, 61.59853599)}
URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


def cone(tic, ra, dec):
    query = {"CIRCLE": f"{ra} {dec} {2 / 3600:.9f}", "TIME": "58100 61500", "FORMAT": "csv"}
    address = requests.Request("GET", URL, params=query).prepare().url
    path = SCR / f"{tic}.csv"
    if not path.exists():
        r = requests.get(address, timeout=(20, 150))
        r.raise_for_status()
        assert b"mjd" in r.content[:500]
        path.write_bytes(r.content)
    raw = path.read_bytes()
    print(tic, len(raw), raw[:120], flush=True)
    return {
        "tic": tic,
        "ra": ra,
        "dec": dec,
        "url": address,
        "bytes": len(raw),
        "sha256": sha256(raw).hexdigest(),
    }


if __name__ == "__main__":
    rows = {}
    for trial in range(20):
        for tic, (ra, dec) in STARS.items():
            if tic in rows:
                continue
            try:
                rows[tic] = cone(tic, ra, dec)
            except (OSError, ValueError, AssertionError, RuntimeError) as exc:
                print(time.strftime("%T"), tic, str(exc)[:65], flush=True)
            time.sleep(2)
        if len(rows) == len(STARS):
            break
        time.sleep(min(100, 20 * (trial + 1)))
    assert len(rows) == len(STARS)
    pd.DataFrame([rows[k] for k in STARS]).to_csv(ROOT / "requests.csv", index=False)
