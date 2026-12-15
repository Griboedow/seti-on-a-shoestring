"""Retrieve only AllWISE catalogue fields and image cutouts used by the frozen colour forecasts."""
import gzip
from astropy.table import Table
from astropy.io import fits
from service import *

IBE="https://irsa.ipac.caltech.edu/ibe/"
TAP="https://irsa.ipac.caltech.edu/TAP/sync"
ARCH="wise/allwise/p3am_cdd"
CAT="designation,ra,dec,w1mpro,w2mpro,w3mpro,w1snr,w3snr,w3sigmpro,cc_flags,nb,ext_flg"


def file(code,item):
    return SCR/(code+"_"+item)


def get(code,item,url,params):
    target=file(code,item)
    if not target.exists():
        for trial in range(3):
            try:
                time.sleep(2.+20*trial)
                r=SESSION.get(url,params=params,timeout=(20,110))
                r.raise_for_status()
                raw=r.content
                if raw[:2]==b"\x1f\x8b":
                    raw=gzip.decompress(raw)
                if item.endswith(".fits"):
                    assert raw.startswith(b"SIMPLE") and len(raw)<60_000_000
                    with fits.open(io.BytesIO(raw)) as hdul:
                        assert hdul[0].data.ndim==2
                elif item.endswith(".csv"):
                    assert raw.startswith(b"designation"),raw[:200]
                else:
                    assert b"coadd_id" in raw
                target.write_bytes(raw)
                break
            except requests.RequestException:
                if trial==2:
                    raise
    print(code,item,target.stat().st_size,flush=True)
    return target


def fetch(row):
    code=row["code"]
    position=row["ra"]+","+row["dec"]
    name=get(code,"tile.tbl",IBE+"search/"+ARCH,dict(POS=position))
    tbl=Table.read(name,format="ascii.ipac")
    tiles=tbl[tbl["band"]==3]
    d=sep(num(row,"ra"),num(row,"dec"),np.array(tiles["crval1"]),np.array(tiles["crval2"]))
    tile=tiles["coadd_id"][np.argmin(d)]
    sql=f"""SELECT {CAT} FROM allwise_p3as_psd WHERE CONTAINS(POINT('ICRS',ra,dec),
    CIRCLE('ICRS',{position},0.253))=1"""
    get(code,"allwise.csv",TAP,dict(QUERY=sql,REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=50000))
    for band in [1,3]:
        url=IBE+f"data/{ARCH}/{tile[:2]}/{tile[:4]}/{tile}/{tile}-w{band}-int-3.fits"
        get(code,f"w{band}.fits",url,dict(center=position,size="0.5"))
    return tile


def main():
    report=[]
    for r in sorted(load("positions.csv"),key=lambda v:v["primary"],reverse=True):
        code=r["code"]
        tile=fetch(r)
        for tag in ("tile.tbl","allwise.csv","w1.fits","w3.fits"):
            b=file(code,tag).read_bytes()
            report.append(dict(code=code,tile=tile,tag=tag,bytes=len(b),sha256=SHA(b)))
        save("image_inputs.csv",report)


if __name__=="__main__":
    main()
