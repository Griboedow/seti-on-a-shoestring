"""Retrieve only 2 arcmin ZTF image cutouts on the close encounter dates."""
from astropy.io import fits
from astropy.wcs import WCS
from concurrent.futures import ThreadPoolExecutor
from coverage import ROOT,SCR,POS,exposures,np,pd
from download import get

BASE = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci"


def parts(e,kind):
    s = str(e.filefracday)
    name = f"ztf_{s}_{e.field:06d}_{e.filtercode}_c{e.ccdid:02d}_o_q{e.qid}_{kind}.fits"
    path = f"{BASE}/{s[:4]}/{s[4:8]}/{s[8:]}/{name}"
    return SCR/name,path,dict(center=f"{e.ra:.8f},{e.dec:.8f}",size="120arcsec",gzip="false")


def check(e):
    m,s = (parts(e,key)[0] for key in ["mskimg","sciimg"])
    mask = fits.getdata(m).astype(int)
    image,h = fits.getdata(s,header=True)
    assert mask.shape==image.shape
    assert abs((h["OBSJD"]-2400000.5-e.mjd)*86400+h["EXPTIME"]/2)<.01
    assert fits.getheader(m)["BIT08"]==8
    y,x = np.indices(mask.shape)
    rows=[]
    for label,(a,b) in [("target",(e.ra,e.dec)),("control",POS["control"])]:
        cx,cy = WCS(h).all_world2pix([[a,b]],0)[0]
        core = np.hypot(x-cx,y-cy)<=3
        assert core.sum()>=24
        flags=mask[core]
        rows.append((e.filefracday,label,cx,cy,core.sum(),np.sum((flags&256)!=0),
                     np.nanmax(image[core]),h["SATURATE"],np.bitwise_or.reduce(flags)))
    return rows


if __name__=="__main__":
    d = exposures("target")
    hits = d.loc[d.minutes.abs()<=15,"scan"]
    q = d[d.scan.isin(hits) & (d.minutes.abs()<=60)]
    tasks=[parts(e,key) for e in q.itertuples() for key in ["mskimg","sciimg"]]
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(get,tasks))
    rows = [r for e in q.itertuples() for r in check(e)]
    out = pd.DataFrame(rows,columns="filefracday object x y core saturated peak saturation_dn mask_or".split())
    print(out.to_string(index=False))
    out.to_csv(ROOT/"masks.csv",index=False,float_format="%.8f")
