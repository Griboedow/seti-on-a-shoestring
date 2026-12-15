"""Build small public inputs, without retrieving any Kepler light curves."""
from pathlib import Path
import gzip
import hashlib
import json
import time
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
CACHE = ROOT/"cache"
CACHE.mkdir(exist_ok=True)
PRED = pd.read_csv(ROOT.parent/"relay/predictions.csv",usecols=["kic","src","dst","source","receiver","weight2","episodes"])
IDS = set(PRED.src)|set(PRED.dst)
NAMES = set(PRED.source)|set(PRED.receiver)
PLANETS = pd.read_csv(ROOT.parent/"relay/planets.csv")
PLANETS = PLANETS[PLANETS.kepoi_name.isin(IDS)]
assert set(PLANETS.kepler_name)==NAMES and len(PLANETS)==20
SYSTEM = {int(float(k[1:])) for k in IDS}
NASA = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
IOP = "https://content.cld.iop.org/journals/1538-3881/167/3/103/revision1/ajad16e2t%d_mrt.txt"


def write(d,name,fmt="%.15g"):
    d.to_csv(ROOT/name,index=False,float_format=fmt,lineterminator="\n")


def obtain(name,url,params=None):
    f = CACHE/name
    if not f.exists():
        r = requests.get(url,params=params,timeout=90)
        r.raise_for_status()
        assert len(r.content)>1000
        f.write_bytes(r.content)
        time.sleep(1.)
    return f


def nasa():
    cols = ("pl_name,pl_refname,pl_orbper,pl_tranmid,pl_imppar,pl_ratdor,pl_orbincl,"
            "pl_orbeccen,pl_orblper,pl_ratror,pl_orbsmax,st_rad,st_mass")
    extra = [c+e for c in cols.split(",")[2:] for e in ("err1","err2")]
    query = "select "+cols+",pl_orbeccenlim,"+",".join(extra)+" from ps where pl_name in ("+",".join("'"+n+"'" for n in sorted(NAMES))+")"
    f = obtain("ps_limits.csv",NASA,{"query":query,"format":"csv"})
    d = pd.read_csv(f)
    d["reference"] = d.pl_refname.str.split(">").str[1].str.split("<").str[0].str.strip()
    keep = ["Q1-Q12 KOI Table","Q1-Q17 DR25 KOI Table","Rowe et al. 2014",
            "Buchhave et al. 2016","Gautier et al. 2012","Bonomo et al. 2023",
            "Lissauer et al. 2013","Ofir et al. 2025"]
    d = d.loc[d.reference.isin(keep)].drop(columns=["pl_refname"])
    assert not d.duplicated(["pl_name","reference"]).any()
    assert len(d.loc[d.reference==keep[1]])==20
    write(d.sort_values(["pl_name","reference"]),"orbit_fits.csv")
    return {"service":NASA,"query":query,"format":"csv"}


def early_times():
    """Only parse signal measurements after reaching the requested target and time interval."""
    filename = ROOT.parent/"timing/table3.tsv.gz"
    origin = {"source":"../timing/table3.tsv.gz","article":"https://doi.org/10.3847/0067-0049/225/1/9",
              "catalog":"https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/225/9/table3",
              "time_cut_BKJD":[120.54,802.34]}
    if not filename.exists():
        data = pd.read_csv(ROOT/"early_times.csv")
        assert set(data.koi).issubset(IDS) and data.measured.between(120.54,802.34).all()
        print("Using the included early timing subset. Full timing cache absent.")
        return origin
    keys = {("%.2f"%float(k[1:])).encode():k for k in IDS}
    rows = []
    with gzip.open(filename,"rb") as f:
        for record in f:
            if record.startswith(b"#"):
                continue
            koi,_,rest = record.partition(b"\t")
            key = keys.get(koi.strip())
            if key is None:
                continue
            number,_,rest = rest.partition(b"\t")
            tn,_,payload = rest.partition(b"\t")
            t = float(tn)+67  # BJD - 2454900 to BKJD
            if not (120.54<=t<=802.34):
                continue
            dt,sd,out,over = payload.split(b"\t")[:4]
            actual = t+float(dt)/1440
            if not (120.54<=actual<=802.34):
                continue
            rows.append(dict(koi=key,number=int(number),expected=t,measured=actual,
                             error_min=float(sd),out=int(out),over=int(over)))
    d = pd.DataFrame(rows)
    d["accepted"] = (d.out==0)&(d.over==0)&d.error_min.between(0,30,inclusive="right")
    assert d.measured.between(120.54,802.34).all()
    write(d.sort_values(["koi","expected"]),"early_times.csv")
    return origin


def judkovsky():
    urls = []
    for table in (1,2,3,6):
        f = obtain(f"J{table}.txt",IOP%table)
        urls.append(dict(table=table,source=IOP%table,sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
        rows = []
        for s in f.read_text(encoding="utf-8").splitlines():
            if table==6:
                if len(s)<300 or not s[290:291].isdigit() or int(float(s[292:299])) not in SYSTEM:
                    continue
                a = s.split()
                row = dict(koi="K%08.2f"%float(s[292:299]),host=int(float(s[292:299])))
                row.update(dict(zip("x y z vx vy vz Mstar Mp epoch a e varpi I Omega M index".split(),map(float,a[:16]))))
            elif table==3:
                if s[:2] not in ("A ","B "):
                    continue
                try:
                    host = int(s[2:6])
                except ValueError:
                    continue
                if host not in SYSTEM:
                    continue
                row = dict(host=host,kic=int(s[18:26]),mass=float(s[61:66]),radius=float(s[81:87]))
            else:
                if s[:2] not in ("A ","B "):
                    continue
                try:
                    koi = "K%08.2f"%float(s[19:26] if table==1 else s[21:28])
                except ValueError:
                    continue
                if koi not in IDS and not (table==1 and int(float(koi[1:])) in SYSTEM and s[2]=="1"):
                    continue
                if table==1:
                    row = dict(koi=koi,adopted=int(s[2]),run=int(s[4]),period=float(s[27:39]),
                               radius_Earth=float(s[112:118]),Ix=float(s[187:193]),
                               Ix_hi=float(s[194:200]),Ix_lo=float(s[201:207]),Iy=float(s[208:215]))
                else:
                    row = dict(koi=koi,adopted=int(s[3]),run=int(s[5]),period=float(s[29:42]),
                               b0=float(s[132:140]),b_hi=float(s[141:149]),b_lo=float(s[150:158]),
                               db_year=float(s[159:170]))
            rows.append(row)
        name = {1:"tilts",2:"chords",3:"stars",6:"states"}[table]
        write(pd.DataFrame(rows),name+".csv",fmt="%.17g" if table==6 else "%.12g")
    return urls


if __name__=="__main__":
    info = dict(archive=nasa(),times=early_times(),dynamics=judkovsky())
    (ROOT/"sources.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf-8")
