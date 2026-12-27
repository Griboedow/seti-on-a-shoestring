"""Recover all frame IDs behind the scans. Check their aggregates before opening images."""
from pathlib import Path
from hashlib import sha256
import gzip
import io
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]
CACHE = PROJECT / "five/remnant/scratch"


def main():
    manifest = pd.read_csv(CACHE / "files.csv")
    row = manifest[manifest.run == "neo"].iloc[0]
    raw = gzip.decompress((CACHE / (row.query[:16]+".csv.gz")).read_bytes())
    assert sha256(raw).hexdigest()==row.sha256
    d = pd.read_csv(io.BytesIO(raw),dtype={"cc_flags":str,"moon_masked":str})
    d = d[d.idx_in==0].copy()
    ra, dec = 91.37515254236, 60.81940106397
    age = (d.mjd-57388.5)/365.25
    d["off"] = np.hypot((d.ra-ra)*3600*np.cos(np.deg2rad(dec))-.290189*age,
                        (d.dec-dec)*3600+.788782*age)
    ok = ((d.off<=1.5)&(d.qual_frame>0)&(d.sso_flg==0)&(d.cc_flags.str[1]=="0")&
          (d.moon_masked.str[1]=="0")&(d.w2sat==0)&(d.w2rchi2<=5)&(d.w2sigmpro>0)&(d.mjd>=56658))
    d = d[ok].sort_values("off").drop_duplicates(["scan_id","frame_num"]).sort_values("mjd")
    d = d[["scan_id","frame_num","mjd","w2mpro","w2sigmpro"]]
    check(d)
    d.to_csv(ROOT / "frames.csv",index=False,float_format="%.12f")


def check(d):
    y = 171787*10**(-.4*d.w2mpro)
    w = (.4*np.log(10)*y*d.w2sigmpro)**-2
    agg = d.assign(weight=w,total=w*y).groupby("scan_id").agg(
        mjd=("mjd","mean"),w=("weight","sum"),y=("total","sum"))
    agg["y"] /= agg.w
    target = pd.read_csv(PROJECT / "floor/target.csv").query("run=='neo'").set_index("scan_id")
    assert set(agg.index) == set(target.index) and len(agg)==289
    for col in ["mjd","w","y"]:
        np.testing.assert_allclose(agg.loc[target.index,col],target[col],rtol=1.e-11,atol=1.e-10)
    print("verified",len(d),"frames in",len(target),"scans")


if __name__=="__main__":
    main()
