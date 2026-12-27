"""Re-use native-pixel aperture extraction and detector calibration in W3."""
import gzip
from astropy.io import fits
from astropy.wcs import WCS

from field import ROOT,SCR,pd,np
from download import MARCH,fetch
from extract import extract,RADII
from missing import correction,stamps


def reader(frame):
    name=f"{frame.scan_id}{frame.frame_num:03d}-w3"
    im,h=fits.getdata(SCR/f"{name}-int-1b.fits",header=True,memmap=False)
    m=fits.getdata(SCR/f"{name}-msk-1b.fits.gz",memmap=False)
    assert im.shape==m.shape
    return im,m.astype(np.int64),WCS(h)


def write(d,name):
    text=d.to_csv(index=False,float_format="%.12g").encode()
    (ROOT/name).write_bytes(gzip.compress(text,mtime=0))


if __name__=="__main__":
    for row in pd.read_csv(ROOT/"downloads.csv").itertuples():
        assert fetch(row.url)["sha256"]==row.sha256
    # Map the W3 magnitude to the original input field, then restore its name.
    stars=pd.read_csv(ROOT/"stars.csv").drop(columns="w2mpro").rename(columns={"w3mpro":"w2mpro"})
    d=pd.concat([extract(f,stars,reader,2.4) for f in MARCH.itertuples()]).reset_index(drop=True)
    d=d.rename(columns={"w2mpro":"w3mpro"}).assign(run="four")
    stamps3=stamps(d,MARCH,reader)
    checks=[]
    for r in RADII:
        values=correction(d,stamps3,r,"four",checks,2.4)
        for k,v in zip(["corrected","unit","loss"],values):
            d[f"{k}{r}"]=v
    write(d,"apertures.csv.gz")
    write(pd.DataFrame(checks),"defects.csv.gz")
    print(d.groupby("role").count().filter(regex="corrected|^sum"))
    print(d[d.role=="target"][["index","saturated","corrected3.5","loss3.5"]])
