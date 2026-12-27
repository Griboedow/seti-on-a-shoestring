"""Public IRSA queries. Cache the original replies under scratch."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests
import time

ROOT = Path(__file__).resolve().parent
SCR = ROOT/"scratch"
SCR.mkdir(exist_ok=True)
SCI = "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci"
LC = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
POS = {"target":(91.37615,60.81809),"control":(91.39461,60.81556)}
FIELDS = ("obsjd,exptime,field,ccdid,qid,filtercode,filefracday,"
          "infobits,seeing,maglimit,ra1,dec1,ra2,dec2,ra3,dec3,ra4,dec4")


def get(item):
    path,url,params = item
    if path.exists():
        return path
    for wait in [0,2,8]:
        time.sleep(wait)
        try:
            r = requests.get(url,params=params,timeout=(15,100))
            r.raise_for_status()
            if path.suffix==".csv":
                assert b"mjd" in r.content[:1500].lower(),r.content[:300]
            elif path.suffix==".tbl":
                assert b"obsjd" in r.content[:1500].lower(),r.content[:300]
            else:
                assert r.content.startswith(b"SIMPLE"),r.content[:300]
            path.write_bytes(r.content)
            print(path.name,len(r.content),flush=True)
            return path
        except (requests.RequestException,AssertionError) as err:
            print(path.name,str(err)[:240],flush=True)
            if wait==8:raise


def queries():
    for label,(ra,dec) in POS.items():
        radius = (15 if label=="target" else 4)/3600
        yield SCR/f"{label}.csv",LC,dict(CIRCLE=f"{ra} {dec} {radius:.9f}",
                   TIME="58100 60371",FORMAT="csv")
        yield SCR/f"{label}.tbl",SCI,dict(POS=f"{ra},{dec}",SIZE="0.008",
                INTERSECT="overlaps",WHERE="obsjd between 2458100.5 and 2460371.5",
                COLUMNS=FIELDS)


if __name__=="__main__":
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(get,queries()))
