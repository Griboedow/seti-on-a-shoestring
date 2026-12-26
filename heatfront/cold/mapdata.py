"""Read small ranges from the nested Planck full-mission HEALPix maps."""
import hashlib
import io
from pathlib import Path
import sys
import time

from astropy.coordinates import SkyCoord
from astropy.io.fits import Header
import numpy as np
import pandas as pd
import requests

BASE="https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/maps/"
CACHE=Path(__file__).resolve().parent/"scratch"
MINUTE=np.pi/10800
EXPECTED={
    ("map",545):"3c9cc22a9113375a9c9294656bdc660022051eeddde2245583831e5b5a6d4176",
    ("map",353):"fec8fcb1e5b965557399d26116851ab68c72cfd3b3e73d432176e1ee53268947",
    ("point",545):"d1f63b607373ec2aba57901350a3858e2142c0256af3df6fb71e9b29a0cd4166",
    ("point",353):"e7fafe3d658d30d26520145dae81345b746e259f5d92b8d903aca56b53b88e9e",
}


def vectors(pixels,order):
    """Nested pixel centers following the HEALPix face and ring convention."""
    n=2**order
    face,sub=np.divmod(pixels,n*n)
    x,y=[sum(((sub>>(2*i+j))&1)<<i for i in range(order)) for j in (0,1)]
    ring=(2+face//4)*n-x-y-1
    nr=np.minimum(np.minimum(ring,4*n-ring),n)
    z=np.where(ring<n,1-nr**2/(3*n*n),
               np.where(ring>3*n,nr**2/(3*n*n)-1,(2*n-ring)*2/(3*n)))
    lon=(2*(face%4)+(face//4!=1)+(x-y)/nr)*(np.pi/4)
    d=np.sqrt(1-z*z)
    return np.column_stack((d*np.cos(lon),d*np.sin(lon),z))


def target_positions():
    cfg=pd.read_csv("centers.csv")
    centers=SkyCoord(cfg.ra,cfg.dec,unit="deg").galactic.cartesian.xyz.value.T
    return cfg,centers


def region(center,radius=92):
    # Subdivide cells near the center with a generous parent-pixel margin.
    ids=np.arange(12*16**2)
    for order in range(4,12):
        margin=2./2**order if order<11 else 0
        ids=ids[(vectors(ids,order)@center)>=np.cos(radius*MINUTE+margin)]
        if order<11:
            ids=(4*ids[:,None]+np.arange(4)).ravel()
    return ids


def parts(pixels):
    # Join nearby nested ranges to limit load on the archive.
    return np.split(pixels,np.flatnonzero(np.diff(pixels)>40000)+1)


def read_range(url,start,end):
    r=requests.get(url,headers={"Range":f"bytes={start}-{end}"},timeout=(12,50),stream=True)
    with r:
        r.raise_for_status()
        assert r.status_code==206 and r.headers["Content-Range"].startswith(f"bytes {start}-{end}/")
        content=r.content
        assert len(content)==end-start+1
        return content


def download(band,ids,stem='map'):
    url=BASE+f"HFI_SkyMap_{band}_2048_R3.01_full.fits"
    headers=CACHE/f"p{band}.hdr"
    if not headers.exists():
        headers.write_bytes(read_range(url,0,28799))
        time.sleep(1.5)
    stream=io.BytesIO(headers.read_bytes())
    Header.fromfile(stream)
    h=Header.fromfile(stream)
    assert h["NSIDE"]==2048 and h["ORDERING"]=="NESTED" and h["COORDSYS"]=="GALACTIC"
    assert h["TTYPE1"]=="I_STOKES" and h["TFORM1"]=="E"
    assert h["TUNIT1"]==("Kcmb" if band==353 else "MJy/sr")
    width,base=h["NAXIS1"],stream.tell()
    groups=parts(ids)
    print("band",band,"ranges",len(groups),"download MB",sum(g[-1]-g[0]+1 for g in groups)*width/1e6,flush=True)
    keep=[]
    if "--count" in sys.argv:
        return
    for i,group in enumerate(groups,1):
        a,b=base+group[0]*width,base+(group[-1]+1)*width-1
        file=CACHE/f"{band}-{a}-{b}.part"
        if not file.exists():
            file.write_bytes(read_range(url,a,b))
            print(band,i,len(groups),a,b,flush=True)
            time.sleep(1.5)
        raw=np.fromfile(file,dtype=">f4").reshape(-1,width//4)
        assert len(raw)==group[-1]-group[0]+1
        keep.append(raw[group-group[0],0])
    output=np.concatenate(keep)
    assert len(output)==len(ids) and np.all(np.isfinite(output)) and np.min(output)>-1e20
    digest=hashlib.sha256(output.astype("<f4").tobytes()).hexdigest()
    print(band,"sha256",digest)
    assert digest==EXPECTED[stem,band]
    np.savez_compressed(CACHE/f"{stem}{band}.npz",pixel=ids,I=output)


if __name__=="__main__":
    CACHE.mkdir(exist_ok=True)
    _,centers=target_positions()
    ids=np.unique(np.concatenate([region(v) for v in centers]))
    for freq in (545,353):
        download(freq,ids)
