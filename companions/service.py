"""Small cached, sequential ADQL queries to the public Gaia archive."""
import csv
import hashlib
import io
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
URL = "https://gea.esac.esa.int/tap-server/tap/sync"
SESSION = requests.Session()
SESSION.headers.update({"User-Agent":"stellar-companions/1.0"})
SHA = lambda b: hashlib.sha256(b).hexdigest()


def query(text, timeout=100, tries=3):
    q = " ".join(text.split())
    key = SHA(q.encode())
    file = SCR/(key+".csv")
    meta = SCR/(key+".json")
    if not file.exists() or not meta.exists():
        for attempt in range(tries):
            time.sleep(1.0 if not attempt else 12 * attempt)
            try:
                t = time.perf_counter()
                resp = SESSION.get(URL,params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",
                                                  MAXREC=50000,QUERY=q),timeout=(20,timeout))
                if resp.status_code in (400,401,403,404,414):
                    raise ValueError(f"{resp.status_code} {resp.text[:550]}")
                resp.raise_for_status()
                raw = resp.content
                if b"<VOTABLE" in raw[:500] or not raw or raw[:1] == b"<":
                    raise ValueError(raw[:650])
                assert len(raw) < 30_000_000
                meta.write_text(json.dumps(dict(query=q,sha256=SHA(raw),bytes=len(raw),
                                               seconds=round(time.perf_counter()-t,3)),indent=2),encoding="utf-8")
                file.write_bytes(raw)
                break
            except requests.RequestException as exc:
                print("retry",key[:8],type(exc).__name__,attempt+1,flush=True)
                if attempt+1==tries:
                    raise
    buf = file.read_bytes()
    assert SHA(buf) == json.loads(meta.read_text(encoding="utf-8"))["sha256"]
    result = list(csv.DictReader(io.StringIO(buf.decode("utf-8-sig"))))
    assert len(result)<50000, "possible TAP row limit"
    return result


def groups(seq,n):
    for i in range(0,len(seq),n):
        yield seq[i:i+n]


def id_query(table, ids, fields, name="source_id", chunk=80):
    answer=[]
    for block in groups(sorted(set(map(int,ids))),chunk):
        values=",".join(map(str,block))
        answer.extend(query(f"SELECT {fields} FROM {table} WHERE {name} IN ({values})"))
    return answer


def save(name,rows,columns=None):
    if not rows and columns is None:
        raise ValueError(f"No schema for {name}")
    cols=columns or list(dict.fromkeys(k for row in rows for k in row))
    with (ROOT/name).open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f, fieldnames=cols, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load(name):
    with (ROOT/name).open(encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def sep(ra,dec,other_ra,other_dec):
    """Great-circle angular distances in arcsec."""
    rad = np.pi/180.
    h = (np.sin((other_dec-dec)*rad/2)**2
         + np.cos(dec*rad)*np.cos(other_dec*rad)*np.sin((other_ra-ra)*rad/2)**2)
    return 2*np.arcsin(np.sqrt(np.clip(h,0,1)))/rad*3600


def cone(ra,dec,arcsec):
    return f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.10f},{dec:.10f},{arcsec/3600:.10f}))"


def num(obj,key,default=np.nan):
    x=obj.get(key)
    return float(x) if x not in ("",None) else default


def yes(value):
    return str(value).lower() in ("true","1","t")
