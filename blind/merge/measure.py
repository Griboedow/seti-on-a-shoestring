"""Single-visit signed WISE fluxes and maximum phases on independent optical clocks."""
from astropy.coordinates import get_body_barycentric
from astropy.constants import c
from astropy.time import Time
from astropy.utils import iers
import astropy.units as u
from archive import np,pd,ID,read,save,sys
iers.conf.auto_download=False
AU_DAYS=(u.au/c).to_value(u.day)


def timed(d):
    # Propagate the Gaia position, then add parallax from the geocenter.
    t=Time(d.mjd.values,format="mjd",scale="utc")
    earth=get_body_barycentric("earth",t).xyz.to_value(u.au)
    a,b=np.radians(d.alpha),np.radians(d.delta)
    ca,sa,cb,sb=np.cos(a),np.sin(a),np.cos(b),np.sin(b)
    x,y,z=earth
    proj=ca*x+sa*y
    d["bjd"]=t.tcb.jd+AU_DAYS*(cb*proj+sb*z)-2455197.5
    dt=(d.mjd-51544.5)/365.25+2000.-d.ref_epoch
    px=d.parallax.fillna(0.).clip(lower=0.)
    dx=((d.ra-d.alpha+180.)%360.-180.)*cb*3600.+(px*(-sa*x+ca*y)-dt*d.pmra)/1000.
    dy=(d.dec-d.delta)*3600.+(px*(-sb*proj+cb*z)-dt*d.pmdec)/1000.
    d["offset"]=np.hypot(dx,dy)
    return d


def scans(stage,stars):
    k=3 if stage=="train" else 2
    data=read(stage+".csv.gz")
    # Keep both signs below threshold. Upper limits only recover the zero point.
    attrs=["flux","sigflux","sat","mpro","sigmpro","rchi2"]
    data=data.rename(columns={"w"+str(k)+a:a for a in attrs})
    pos=stars[[ID,"ra","dec","pmra","pmdec","parallax","ref_epoch"]]
    data=data.merge(pos.rename(columns={"ra":"alpha","dec":"delta"}),on=ID,validate="m:1")
    d=timed(data)
    d=d[d.offset<=1.5].drop_duplicates([ID,"scan_id","frame_num"],keep=False)
    accept=((d.qual_frame>0)&(d.sso_flg==0)&(d.nb==1)&(d.cc_flags.str[k-1]=="0")&
             (d.moon_masked.str[k-1]=="0")&(d.sat==0)&(d.rchi2<=5)&(d.sigflux>0)&
             d.flux.notna()&d.mpro.notna())
    d=d[accept].copy()
    dn=np.where(d.sigmpro.notna(),d.flux,d.flux.clip(lower=0)+2*d.sigflux)
    keep=dn>0
    d=d[keep].copy()
    scale=(31674. if k==3 else 171787.)*10**(-.4*d.mpro)/dn[keep]
    d["err"]=scale*d.sigflux
    d["f"]=scale*d.flux
    d["weight"]=1/d.err**2
    for p in ["bjd","mjd","f"]:
        d[p]=d[p]*d.weight
    d["nf"]=1
    t=d.groupby([ID,"scan_id"]).agg({"weight":"sum","bjd":"sum","mjd":"sum","f":"sum",
                                     "nf":"sum","offset":"max"}).reset_index()
    for p in ["bjd","mjd","f"]:
        t[p]=t[p]/t.weight
    t["error"]=t.weight**-.5
    t=t.sort_values([ID,"mjd"]).drop(columns=["weight"])
    t["visit"]=(t.groupby(ID).mjd.diff()>10).groupby(t.source_id).cumsum()
    d=t.merge(stars,on=ID,validate="m:1")
    dt=d.bjd-d.reference_time
    d["phase"]=(dt*d.frequency)%1
    outside=np.ones(len(d),dtype=bool)
    for p in ["p","s"]:
        gap=abs((d.phase-d[p+"_phase"]+.5)%1-.5)
        edge=d[p+"_duration"]/2+np.hypot(d[p+"_phase_error"],dt*d.frequency_error)
        outside&=(gap>edge)&(d[p+"_duration"]>0)
    d["outside"]=outside
    cols=[ID,"scan_id","visit","mjd","bjd","phase","f","error","nf","offset","outside"]
    return d[cols]


def design(phase):
    p=2*np.pi*phase
    return np.column_stack((np.ones(len(p)),np.cos(p),np.sin(p),np.cos(2*p),np.sin(2*p)))


def solution(g):
    if len(g)<8:return None
    x=design(g.phase.to_numpy())
    error=g.error.to_numpy()
    a=x/error[:,None]
    t=np.sort(g.phase.to_numpy())
    if np.max(np.diff(np.r_[t,1+t[0]]))>.4 or np.linalg.cond(a)>20:return None
    cov=np.linalg.inv(a.T@a)
    proj=cov@(a.T/error)
    lev=(x*proj.T).sum(axis=1)
    return x,proj,cov,lev,error


def estimate(sol,flux):
    x,proj,cov,lev,error=sol
    beta=proj@flux
    residual=flux-x@beta
    factor=np.maximum(1,((residual/error[:,None])**2).sum(axis=0)/(len(x)-5))**.5
    level=beta[0]
    ok=level>5*factor*np.sqrt(cov[0,0])
    rows={}
    for k,j in [(1,1),(2,3)]:
        vec=beta[j:j+2]
        amplitude=np.linalg.norm(vec,axis=0)
        unit=vec/np.maximum(amplitude,1e-30)
        unc=np.sum(unit*(cov[j:j+2,j:j+2]@unit),axis=0)**.5*factor
        # Exact response on deleting each scan with weights and visits fixed.
        slopes=vec[:,None,:]-proj[j:j+2,:,None]*residual/np.maximum(1-lev[:,None],1e-15)
        rows[k]=dict(level=level,ok=ok,amplitude=amplitude/level,sigma=unc/level,
                     snr=amplitude/np.maximum(unc,1e-30),
                     peak=np.arctan2(vec[1],vec[0])/(2*np.pi)%1,
                     unit=unit,slopes=slopes)
    return rows


def groups(t):
    return {i:g[g.visit==0].reset_index(drop=True) for i,g in t.groupby(ID)}


def fit_all(t,stage):
    stars=read("sample.csv")
    fits=[]
    visits=groups(t)
    for row in stars.itertuples():
        for variant in ["full","outside"]:
            g=visits.get(row.source_id,t.iloc[:0])
            if variant=="outside":g=g[g.outside]
            sol=solution(g)
            fit=estimate(sol,g.f.to_numpy()[:,None]) if sol else {}
            for k in (1,2):
                info=dict(source_id=row.source_id,stratum=row.stratum,isolated=row.isolated,
                          subset=variant,k=k,n=len(g),supported=False,strong=False)
                if k in fit:
                    h=fit[k]
                    for name in ["level","amplitude","sigma","snr","peak"]:
                        info[name]=h[name][0]
                    info["supported"]=bool(h["ok"][0])
                    info["strong"]=(info["supported"] and info["amplitude"]>=(.05 if stage=="train" else .03)
                                    and info["snr"]>=3)
                fits.append(info)
    return pd.DataFrame(fits)


def evaluate(stage):
    t=scans(stage,read("optical.csv.gz"))
    save(t,stage+"_scans.csv.gz")
    f=fit_all(read(stage+"_scans.csv.gz"),stage)
    save(f,stage+"_fits.csv.gz")
    print("Frames and scans",t.nf.sum(),len(t),"stars",t.source_id.nunique())
    print(f.groupby(["subset","stratum","k"])[["supported","strong"]].sum())


if __name__=="__main__":
    assert sys.argv[1] in ("train","test")
    evaluate(sys.argv[1])
