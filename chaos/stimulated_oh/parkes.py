"""A narrow, read-only PSRFITS client for the selected public Parkes records."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from threading import local
import csv
import hashlib
import json
import sys
import time
import warnings
import requests
import numpy as np
from astropy.coordinates import SkyCoord,EarthLocation,LSRK
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
import astropy.units as u

ROOT=Path(__file__).resolve().parent
CACHE=ROOT/"scratch"
TAP="https://data.csiro.au/psrdavo/tap/sync"
DAP="https://data.csiro.au/dap/ws/v2/collections/"
IDS=(2480203,2480209,2507776,2507779,2543781,2543784)
FIELDS="id,projid,date_obs,src_name,obsfreq,obsbw,obsnchan,backend,frontend,obs_mode,filename,filesize,obs_length,data_collection_id,doi"
WHERE=" FROM psrda.pulsar_obs WHERE (src_name LIKE '%1644-4559%' OR src_name LIKE '%1641-45%') AND obstype='raw'"
C=299792.458
REST=1720.52998
N=768
ROWS=56
TLS=local()
iers.conf.auto_download=False


def digest(b):
    return hashlib.sha256(b).hexdigest()


def read(name):
    with (ROOT/name).open(encoding="utf-8",newline="") as stream:
        return list(csv.DictReader(stream))


def write(name,rows):
    with (ROOT/name).open("w",encoding="utf-8",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def index():
    p=CACHE/"all.csv"
    if not p.exists():
        r=requests.get(TAP,params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=30000,
                      QUERY="SELECT TOP 30000 "+FIELDS+WHERE),timeout=100)
        r.raise_for_status()
        p.write_bytes(r.content)
    allrows=read(p)
    assert len(allrows)<30000
    pool=[r for r in allrows if r["src_name"].startswith("J1644-4559") and
          (r["obsfreq"],r["obsbw"],r["obsnchan"])==("1664","128","262144")]
    selected=[]
    for date in ("2022-02-17","2022-07-10","2023-02-05"):
        ok=[r for r in pool if r["projid"]=="PX500" and r["obs_mode"]=="PSR" and
            r["src_name"]=="J1644-4559" and int(r["obs_length"])>=575000 and r["date_obs"].startswith(date)]
        selected+=sorted(ok,key=lambda r:r["date_obs"])[:2]
    assert tuple(int(r["id"]) for r in selected)==IDS
    return selected,pool


def get(url,start,length,total):
    if not hasattr(TLS,"session"):
        TLS.session=requests.Session()
    for i in range(5):
        try:
            last=start+length-1
            hdr={"Range":f"bytes={start}-{last}","Accept-Encoding":"identity"}
            with TLS.session.get(url,headers=hdr,timeout=(12,100),stream=True) as r:
                if r.status_code==403:
                    raise RuntimeError("Archive link expired. Rerun to refresh.")
                if r.status_code!=206:
                    raise requests.RequestException("Range response unavailable")
                assert r.headers["Content-Range"]==f"bytes {start}-{last}/{total}"
                b=r.content
                if len(b)!=length:
                    raise requests.RequestException("Incomplete range")
                return b,r.url
        except requests.RequestException:
            if i==4:
                raise RuntimeError(f"Unable to read bytes {start}-{last}") from None
            time.sleep(i+1)


def metadata(row,j):
    i=row["id"]
    size=int(float(row["filesize"]))
    url=DAP+row["data_collection_id"]+"/downloadfile?fileName=raw/"+row["filename"]
    p=CACHE/f"pilot_{i}.hdr"
    q=p.with_suffix(".freq")
    if not p.exists() or not q.exists():
        b,link=get(url,0,46080,size)
        p.write_bytes(b)
        q.write_bytes(get(link,37440+108+8*246000,120000,size)[0])
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="File may have been truncated")
        with fits.open(p) as f:
            a=f[0].header
            sub=f["SUBINT"]
            h=sub.header
            assert a["SRC_NAME"]=="J1644-4559" and a["PROJID"]=="PX500"
            assert h["NBIN"]==128 and h["POL_TYPE"]=="AABBCRCI" and f[1].data["DEDISP"][0]==1
            assert h["NCHAN"]==262144 and h["NAXIS1"]==279969900 and h["NAXIS2"]>=ROWS
            assert sub._data_offset==37440
            assert [sub.columns.dtype.fields[k][1] for k in ("DAT_FREQ","DAT_WTS","DAT_SCL","DATA")]==[108,2097260,7340140,11534444]
            ts=a["STT_IMJD"]+(a["STT_SMJD"]+a["STT_OFFS"]+int(row["obs_length"])/2000)/86400
            site=EarthLocation.from_geocentric(*[float(a["ANT_"+k])*u.m for k in "XYZ"])
            sky=SkyCoord(a["RA"],a["DEC"],unit=("hourangle","deg"))
            star=SkyCoord(sky.ra,sky.dec,distance=1*u.kpc,pm_ra_cosdec=0*u.mas/u.yr,
                          pm_dec=0*u.mas/u.yr,radial_velocity=0*u.km/u.s)
            vc=star.transform_to(LSRK()).radial_velocity+sky.radial_velocity_correction(obstime=Time(ts,format="mjd"),location=site)
            vc=vc.to_value("km/s")
            freq=np.frombuffer(q.read_bytes(),dtype=">f8")
            assert np.allclose(np.diff(freq),h["CHAN_BW"],rtol=0,atol=1.e-10)
            pred=REST*(1+(vc+45.)/C)
            ix=int(np.argmin(abs(freq-pred)))-N//2
            assert ix>0 and ix+N<len(freq)
            return dict(epoch="ABC"[j//2],id=i,date=row["date_obs"],doi=row["doi"],url=url,
                        size=size,rows=h["NAXIS2"],mid_mjd=ts,correction_kms=vc,predicted_mhz=pred,
                        channel=246000+ix,first_mhz=freq[ix],header_sha256=digest(p.read_bytes()),
                        frequency_sha256=digest(q.read_bytes()))


def lock(create=False):
    p=ROOT/"parkes_lock.json"
    d={k:digest((ROOT/k).read_bytes().replace(b"\r\n",b"\n")) for k in
       ("protocol.md","parkes_plan.md","parkes.py","observations.csv")}
    if create and not p.exists():
        p.write_text(json.dumps(d,indent=2)+"\n",encoding="utf-8")
    assert json.loads(p.read_bytes())==d


def ranges(r):
    start=int(r["channel"])
    for j in range(ROWS):
        base=37440+279969900*j
        yield j,"weight",base+2097260+4*start,4*N
        for pol in (0,1):
            t=start+pol*262144
            yield j,"scale"+str(pol),base+7340140+4*t,4*N
            yield j,"power"+str(pol),base+11534444+256*t,256*N


def localpath(r,j,name):
    return CACHE/f"{r['id']}_{j:02d}_{name}.bin"


def download(r,pool):
    tasks=list(ranges(r))
    if any(not localpath(r,j,name).exists() for j,name,_,_ in tasks):
        b,url=get(r["url"],0,46080,r["size"])
        assert digest(b)==r["header_sha256"]
    def fetch(args):
        j,name,start,n=args
        p=localpath(r,j,name)
        if not p.exists():
            b=get(url,start,n,r["size"])[0]
            p.write_bytes(b)
        b=p.read_bytes()
        assert len(b)==n
        return dict(id=r["id"],row=j,kind=name,first=start,last=start+n-1,sha256=digest(b))
    return list(pool.map(fetch,tasks))


if __name__=="__main__":
    CACHE.mkdir(exist_ok=True)
    if sys.argv[1]=="select":
        rows,pool=index()
        print(len(pool),sum(r["obs_mode"]=="PSR" for r in pool))
        records=[metadata(r,j) for j,r in enumerate(rows)]
        if not (ROOT/"observations.csv").exists():
            write("observations.csv",records)
        lock(True)
    else:
        lock()
        with ThreadPoolExecutor(6) as pool:
            for epoch in sys.argv[1]:
                result=[]
                for r in read("observations.csv"):
                    if r["epoch"]==epoch:
                        then=time.time()
                        result+=download(r,pool)
                        print(epoch,r["id"],len(result),round(time.time()-then,1),"seconds",flush=True)
                write(epoch+"_ranges.csv",result)
