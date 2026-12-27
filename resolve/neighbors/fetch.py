"""Campaign geometry without photometric selection. Download only chosen target files."""
from pathlib import Path
import io, time, zlib, hashlib, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests
from astropy.io import fits

HERE=Path(__file__).resolve().parent
SCR=HERE/"scratch"
SCR.mkdir(exist_ok=True)
CAT="https://raw.githubusercontent.com/rodluger/everest/master/everest/missions/k2/tables/c15.stars"
S3="https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/c15/"
TARGET=249706694
PRIOR=[249704360,249708809,249705070,249702101,249704543,249710690,249700088,249713491,249713323,249713897]


def filename(i):
    return f"ktwo{i}-c15_lpd-targ.fits.gz"


def fetch(i,full=False):
    key=filename(i)
    url=S3+f"{i//100000*100000}/{i%100000//1000*1000:05d}/"+key
    dest=SCR/(key if full else str(i)+".header")
    if not dest.exists():
        for trial in range(4):
            try:
                opts={} if full else {"Range":"bytes=0-32767"}
                r=requests.get(url,headers=opts,timeout=(15,100))
                if r.status_code==404:
                    return None
                r.raise_for_status()
                if full:
                    assert r.status_code==200 and r.content.startswith(b"\x1f\x8b")
                    dest.write_bytes(r.content)
                else:
                    dest.write_bytes(zlib.decompressobj(31).decompress(r.content)[:28800])
                break
            except (requests.RequestException,AssertionError):
                if trial==3:
                    raise
                time.sleep(2**trial)
    return dest


def header(row):
    i,kp=row
    f=fetch(i)
    info=dict(epic=i,kp=kp,prior=i in PRIOR)
    if f is None:
        return info
    b=io.BytesIO(f.read_bytes())
    main,pixel=(fits.Header.fromfile(b) for _ in range(2))
    assert main["KEPLERID"]==i
    w,h=map(int,pixel["TDIM4"][1:-1].split(","))
    return dict(**info,channel=main["CHANNEL"],left=pixel["1CRV4P"],
                bottom=pixel["2CRV4P"],width=w,height=h)


def geometry():
    p=SCR/"everest.csv"
    if not p.exists():
        r=requests.get(CAT,timeout=60)
        r.raise_for_status()
        p.write_bytes(r.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest()=="b94bede3d7952e5efab737dea72c7cde9cb0e5bef06b49dba8516c32d98aa65e"
    t=pd.read_csv(p,names=["epic","kp","channel","short"])
    d=t[t.channel==42].sort_values("epic")
    assert len(d)==408 and d.epic.is_unique
    with ThreadPoolExecutor(8) as pool:
        rows=list(pool.map(header,zip(d.epic,d.kp)))
    out=pd.DataFrame(rows)
    out.to_csv(HERE/"geometry.csv",index=False,float_format="%.8g")
    print(out.channel.value_counts(dropna=False))
    print(out[(out.left<=550)&(out.left+out.width>550)])
    print(out[(out.bottom<=231)&(out.bottom+out.height>231)])


def chosen():
    d=pd.read_csv(HERE/"geometry.csv")
    assert len(d)==408 and d.epic.is_unique and d.channel.eq(42).all()
    col=d[(d.left<=550)&(d.left+d.width>550)]
    bright=d[d.kp.between(8.5,10.5)&~d.prior].copy()
    bright["distance"]=abs(bright.kp-9.677)
    keep=[]
    for e in bright.sort_values(["distance","epic"]).itertuples():
        if all(e.left+e.width<=a.left or a.left+a.width<=e.left or
               e.bottom+e.height<=a.bottom or a.bottom+a.height<=e.bottom for a in keep):
            keep.append(e)
    return list(dict.fromkeys([TARGET,*col.epic,*[el.epic for el in keep]]))


def archive(i):
    path=fetch(i,True)
    if path is None:
        raise ValueError(f"No pixel file for {i}")
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    print(i,path.stat().st_size,flush=True)
    return dict(epic=i,bytes=path.stat().st_size,sha256=digest)


if __name__=="__main__":
    if "--geometry" in sys.argv:
        geometry()
    else:
        with ThreadPoolExecutor(5) as pool:
            rows=list(pool.map(archive,chosen()))
        manifest=HERE/"files.csv"
        out=pd.DataFrame(rows)
        if manifest.exists():
            pd.testing.assert_frame_equal(out,pd.read_csv(manifest))
        else:
            out.to_csv(manifest,index=False)
