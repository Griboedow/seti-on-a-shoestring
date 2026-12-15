"""Fetch and verify only the fourth event from the frozen CHIME selection."""
from pathlib import Path
import sys
import json
import requests

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"chime_grid"))
import retrieve
retrieve.CACHE=HERE/"scratch"
NAME="FRB20190411C_36370989_beamformed.h5"
FILE=retrieve.CACHE/NAME


def check(fetch=False):
    retrieve.CACHE.mkdir(exist_ok=True)
    event=retrieve.selected()[3]
    assert event["tns_name"]==NAME.split("_")[0] and float(event["DM"])==233.714
    source=HERE/"source.json"
    if fetch:
        with requests.Session() as s:
            d=retrieve.inventory(s,NAME)
            print(d,flush=True)
            d["sha256"]=retrieve.obtain(s,NAME,d)
        if not source.exists():
            source.write_bytes((json.dumps(d,indent=2)+"\n").encode())
        assert d==json.loads(source.read_bytes())
    else:
        d=json.loads(source.read_bytes())
        assert retrieve.verify(FILE,d)==d["sha256"]
    return d


if __name__=="__main__":
    print(check("--fetch" in sys.argv))
