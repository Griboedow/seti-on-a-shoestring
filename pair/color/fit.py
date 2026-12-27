"""Estimate simultaneous W1 and W2 projections with four saturation ceilings."""
import gzip
import io
import hashlib
from download import np, pd, HERE, PROJECT, FIELD, CACHE, archive
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
import astropy.units as u
from astropy.constants import c
from astropy.utils import iers

iers.conf.auto_download = False


def frames():
    meta = FIELD[["star","ra","dec"]].copy()
    meta.loc[-1] = [0, archive.R, archive.D]
    meta.columns = ["idx_in","a","b"]
    bands = []
    keys = ["idx_in","scan_id","frame_num","mjd","ra","dec"]
    inputs = pd.read_csv(HERE/"inputs.csv")
    for k in [1,2]:
        blocks = []
        batches = inputs[inputs.band==k]
        assert list(batches["first"]) == list(range(0,len(FIELD)+1,48))
        for r in batches.itertuples():
            raw = gzip.decompress((CACHE/(r.query[:16]+".csv.gz")).read_bytes())
            assert hashlib.sha256(raw).hexdigest() == r.sha256
            blocks.append(pd.read_csv(io.BytesIO(raw),dtype=archive.DTYPE))
        t = pd.concat(blocks).merge(meta,on="idx_in",validate="many_to_one")
        age = (t.mjd-57388.5)/365.25*(t.idx_in==0)
        t["dist"] = np.hypot((t.ra-t.a)*3600*np.cos(np.radians(t.b))-.290189*age,
                             (t.dec-t.b)*3600+.788782*age)
        w = f"w{k}"
        retain = ((t.dist<=1.5)&(t.qual_frame>0)&(t.sso_flg==0)&
                  (t.cc_flags.str[k-1]=="0")&(t.moon_masked.str[k-1]=="0")&
                  (t[w+"sigmpro"]>0)&(t[w+"rchi2"]<=5)&(t.mjd>=56658)&
                  ~t.mjd.between(60492,60523,inclusive="left")&
                  t[w+"sat"].between(0,.1 if k==1 else 0))
        t = t[retain].sort_values("dist").drop_duplicates(keys[:3])
        f = 10**(-.4*t[w+"mpro"])
        t[w] = 1/(f*t[w+"sigmpro"])**2
        t[w+"f"] = t[w]*f
        bands.append(t[keys + [w,w+"f"] + (["a","b","w1sat"] if k==1 else [])])
    return bands[0].merge(bands[1],on=keys,validate="one_to_one").rename(columns={"idx_in":"star"})


def scans(d):
    z = d.assign(partial=d.w1sat>0).groupby(["star","scan_id"]).agg(
        mjd=("mjd","mean"), a=("a","first"), b=("b","first"),
        w1=("w1","sum"), w2=("w2","sum"), w1f=("w1f","sum"), w2f=("w2f","sum"),
        n=("w1sat","size"), saturated=("partial","sum")).reset_index()
    ep = pd.read_csv(PROJECT/"floor/fits.csv").query("star==0").sort_values("visit")
    dist = np.abs(z.mjd.to_numpy()[:,None]-ep.mjd.to_numpy())
    z["visit"] = dist.argmin(axis=1)
    z = z[dist.min(axis=1)<=9].copy()
    t = Time(z.mjd.to_numpy(),format="mjd",scale="utc")
    a,b = np.radians(z[["a","b"]].to_numpy().T)
    n = np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
    xyz = get_body_barycentric("earth",t).xyz.to_value(u.au).T
    bjd = t.tdb.jd+(xyz*n).sum(1)*(u.au/c).to(u.day).value
    clock = pd.read_csv(PROJECT/"epoch/fits.csv").query("mode=='joint' and band=='rv' and not elliptic").iloc[0]
    z["phase"] = ((bjd-clock.epoch)/clock.period-clock.combined_W2)%1
    return z


def fit(g):
    p = np.sort(g.phase.to_numpy())
    if len(p)<8 or np.diff(np.r_[p,p[0]+1]).max()>.4:
        return
    a = 2*np.pi*g.phase.to_numpy()
    X = np.c_[np.ones(len(g)),np.cos(a),np.sin(a),np.cos(2*a),np.sin(2*a)]
    out = dict(scans=len(g),frames=g.n.sum(),sat=g.saturated.sum())
    for k in ["w1","w2"]:
        w = np.sqrt(g[k].to_numpy())
        y = g[k+"f"].to_numpy()/w**2
        A = X*w[:,None]
        if np.linalg.cond(A)>10:
            return
        b = np.linalg.lstsq(A,w*y,rcond=None)[0]
        if b[0]<=0:
            return
        out[k] = b[1]/b[0]
        out[k+"sin"] = b[2]/b[0]
        if k=="w1":
            added = y[:,None]+.01*b[0]*X[:,[1,3]]
            recover = np.linalg.lstsq(A,w[:,None]*added,rcond=None)[0]
            assert np.max(abs(recover[1]/recover[0]-out[k]-[.01,0]))<1e-10
    return out


if __name__=="__main__":
    d = frames()
    rows = []
    for ceiling in [.07,0,.03,.10]:
        f = d[d.w1sat<=ceiling]
        print(ceiling,len(f),sum(f.star==0),flush=True)
        s = scans(f)
        for (star,visit),g in s.groupby(["star","visit"]):
            result = fit(g)
            if result:
                rows.append(dict(limit=ceiling,star=star,visit=visit,**result))
    z = pd.DataFrame(rows)
    z.to_csv(HERE/"fits.csv.gz",index=False,float_format="%.11g",compression={"method":"gzip","mtime":0})
    z[z.star==0].to_csv(HERE/"target.csv",index=False,float_format="%.11g")
