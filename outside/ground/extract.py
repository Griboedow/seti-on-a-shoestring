"""Refresh the compact ASAS-SN V extracts and ESO observation metadata."""
from pathlib import Path
import io
import requests
import pandas as pd

ROOT = Path(__file__).resolve().parent
SOURCES = {"hd": "7703e6da-f8fd-5647-a719-353d6f63b6f2",
           "lhs": "dd3471e0-4c1b-5a21-88ef-b6d27997f551"}
for name, key in SOURCES.items():
    r = requests.get(f"https://asas-sn.osu.edu/photometry/{key}.csv", timeout=40)
    r.raise_for_status()
    d = pd.read_csv(io.BytesIO(r.content))
    d.sort_values(["hjd","camera"]).to_csv(ROOT/f"{name}_v.csv",index=False)

q = ("select TOP 2000 instrument_name,obs_id,t_min,t_max from ivoa.ObsCore "
     "where t_min between 57993 and 58078 and "
     "1=contains(point('ICRS',234.27559,-19.14292),s_region)")
r = requests.get("https://archive.eso.org/tap_obs/sync",timeout=60,
                 params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q))
r.raise_for_status()
assert r.text.startswith("instrument_name,obs_id,t_min,t_max")
(ROOT/"eso.csv").write_text(r.text)
