"""Offline cross-checks from archived source rows. No analysis imports."""
from pathlib import Path
from hashlib import sha256
import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric,SkyCoord
from astropy.time import Time
from astropy.utils import iers
from astropy import units as u
from astropy.constants import c

ROOT=Path(__file__).resolve().parent
ID="source_id"
iers.conf.auto_download=False
TWO_PI=2*np.pi


def load(file):
    return pd.read_csv(ROOT/file,dtype={"scan_id":str,"var_flg":str,"var_flg_all":str,
                                        "cc_flags":str,"moon_masked":str})


def close(a,b,abs_err=2e-8):
    np.testing.assert_allclose(a,b,atol=abs_err,rtol=2e-8)


def check_flags(target,stage,year):
    stars=load(stage+".csv.gz").merge(target,on=ID,suffixes=("_obs",""))
    t=year-stars.ref_epoch
    pos=SkyCoord((stars.ra+t*stars.pmra/3.6e6/np.cos(np.radians(stars.dec))).values,
                 (stars.dec+t*stars.pmdec/3.6e6).values,unit="deg")
    obs=SkyCoord(stars.ra_obs.values,stars.dec_obs.values,unit="deg")
    sep=pos.separation(obs).arcsec
    assert max(sep)<4.01
    stars["count"]=stars.groupby(ID).ra.transform("count")
    g=stars[sep<=1.5]
    t=g[~g.duplicated(ID,keep=False)].copy()
    if stage=="catalog":
        assert len(t)==6015
        t["primary"]=t.var_flg.str.match(r"..[89]")
        t["large"]=t.var_flg.str.match(r".[89]")&~t.primary
        bright=t[~t.primary&t.ph_qual.str.match(r"..[ABC]")].sort_values(["w3mpro",ID])
        for k,r in [("W3",t[t.primary]),("W2",bright[bright.large][:256]),("field",bright[~bright.large][:384])]:
            s=load("sample.csv")
            assert set(r.source_id)==set(s.loc[s.stratum==k,ID])
            isolated=r[(r.nb==1)&(r["count"]==1)&(r.w3sat==0)&r.cc_flags.str.match("..0")]
            assert set(isolated.source_id)==set(s.loc[(s.stratum==k)&s.isolated,ID])
    else:
        z=load("flags.csv").set_index(ID)
        t=t.set_index(ID)
        for i,r in z.iterrows():
            v=t.loc[i,"var_flg"] if i in t.index else None
            if v is not None:assert v==r.var_flg_all
            for key,limit in [("audit",4),("w1_audit",1)]:
                digits=[] if v is None else [int(a) for a in v[:limit] if a.isdigit()]
                tag=("unmatched" if v is None else "no_digits" if not digits
                     else "kept" if max(digits)>=6 else "missed")
                assert tag==r[key]


def check_scans(target,stage,k):
    t=load(stage+".csv.gz").merge(target,on=ID,suffixes=("_obs",""))
    m=Time(t.mjd.values,format="mjd",scale="utc")
    earth=get_body_barycentric("earth",m).xyz.to_value(u.au)
    coord=SkyCoord(t.ra.values,t.dec.values,unit="deg")
    sky=SkyCoord(t.ra_obs.values,t.dec_obs.values,unit="deg")
    sight=coord.cartesian.xyz.value
    proj=(earth*sight).sum(axis=0)
    travel=(m.jyear-t.ref_epoch.values)/1000.
    # Local tangent axes at the optical position.
    east=np.cross([0,0,1.],sight.T)
    east/=np.linalg.norm(east,axis=1)[:,None]
    north=np.cross(sight.T,east)
    plx=t.parallax.fillna(0.).clip(lower=0.).values/1000.
    dx,dy=coord.spherical_offsets_to(sky)
    off=[a.arcsec-travel*b.values+plx*(earth.T*v).sum(axis=1)
         for a,b,v in [(dx,t.pmra,east),(dy,t.pmdec,north)]]
    t["bjd"]=(m.tcb.jd-2455197.5)+proj*(u.au/c).to_value(u.day)
    t=t[np.hypot(*off)<=1.5].copy()
    t=t[t.groupby([ID,"scan_id","frame_num"]).ra.transform("count")==1]
    prefix="w"+str(k)
    flux,sig,sat,mag,merr,chi=[t[prefix+a] for a in ("flux","sigflux","sat","mpro","sigmpro","rchi2")]
    valid=(t.nb==1)&(t.qual_frame>0)&(t.sso_flg==0)&(chi<=5)&(sat==0)&(sig>0)
    for col in ["cc_flags","moon_masked"]:valid&=t[col].str.get(k-1).eq("0")
    top=flux.where(merr.notna(),flux.clip(lower=0)+2*sig)
    coeff=({2:171787.,3:31674.}[k]*10**(-mag/2.5))/top
    t["f"]=flux*coeff
    t["w"]=1/(sig*coeff)**2
    z=t[valid&top.gt(0)&t.f.notna()].copy()
    for col in ["f","bjd","mjd"]:z[col]*=z.w
    z=z.groupby([ID,"scan_id"]).agg(f=("f","sum"),w=("w","sum"),bjd=("bjd","sum"),
                                     mjd=("mjd","sum"),nf=("w","size")).sort_index()
    d=load(stage+"_scans.csv.gz").set_index([ID,"scan_id"]).sort_index()
    assert z.index.equals(d.index)
    close(z.nf,d.nf)
    for col in ["f","bjd","mjd"]:close(z[col]/z.w,d[col])
    close(z.w**-.5,d.error)
    h=d.reset_index().merge(target,on=ID)
    dt=h.bjd-h.reference_time
    close((h.frequency*dt)%1,h.phase)
    outside=np.ones(len(d),bool)
    for p in ["p","s"]:
        dt0=h.phase-h[p+"_phase"]
        err=np.sqrt((h.frequency_error*dt)**2+h[p+"_phase_error"]**2)
        outside&=(abs(dt0-np.rint(dt0))>h[p+"_duration"]*.5+err)&(h[p+"_duration"]>0)
    assert np.array_equal(outside,h.outside)
    print(stage,len(z),"scan sums agree")


def fit_first(h,mask,validation):
    if h is None:return 0,None
    begin=h.sort_values("mjd")
    t=begin[(begin.mjd.diff()>10).cumsum()==0]
    if mask:t=t[t.outside]
    n=len(t)
    angle=t.phase.values
    if n<8 or np.diff(np.r_[np.sort(angle),angle.min()+1]).max()>.4:return n,None
    z=np.exp(1j*TWO_PI*angle)
    x=np.array([np.ones(n),z.real,z.imag,(z*z).real,(z*z).imag]).T
    e=t.error.values
    a=x/e[:,None]
    y=t.f.values/e
    b,_,rank,s=np.linalg.lstsq(a,y,rcond=None)
    if rank<5 or s[0]>20*s[-1]:return n,None
    r=np.linalg.qr(a,mode="r")
    inv=np.linalg.inv(r)
    cov=(inv@inv.T)*max(1,np.linalg.norm(a@b-y)**2/(n-5))
    refits=None
    if validation:
        refits=np.array([np.linalg.lstsq(np.delete(a,j,axis=0),np.delete(y,j),rcond=None)[0]
                         for j in range(n)])
    return n,(b,cov,refits,np.average(t.f,weights=e**-2))


def amplitude(fit,k,threshold,add=0.):
    b,cov,deleted,mean=fit
    j=2*k-1
    # Each injected sinusoid lies exactly in the fitted basis. Its coefficients
    # add even to the scan deletion fits and leave all residual errors unchanged.
    z=b[j]+1j*b[j+1]+mean*add
    u=z/np.abs(z)
    err=np.sqrt(u.real**2*cov[j,j]+2*u.real*u.imag*cov[j,j+1]+u.imag**2*cov[j+1,j+1])
    ok=b[0]>5*np.sqrt(cov[0,0])
    detected=ok&(np.abs(z)>=threshold*b[0])&(np.abs(z)>=3*err)
    out=None
    if deleted is not None:
        out=(deleted[:,j]+1j*deleted[:,j+1])[:,None]+mean*add
    return ok,detected,u,out,[b[0],np.abs(z)/b[0],err/b[0],np.abs(z)/err,(np.angle(z)/TWO_PI)%1]


def verify_experiment():
    groups=[]
    for stage in ["train","test"]:
        groups.append(dict(tuple(load(stage+"_scans.csv.gz").groupby(ID))))
    pred=load("predictions.csv.gz")
    ids=load("sample.csv")
    assert len(pred)==4*len(ids) and not pred.duplicated([ID,"subset","k"]).any()
    assert pred[[ID,"stratum","isolated"]].drop_duplicates().reset_index(drop=True).equals(
        ids[[ID,"stratum","isolated"]])
    rng=np.random.default_rng(1817)
    shifts={i:np.exp(1j*TWO_PI*rng.random(4096)) for i in ids.source_id}
    draws={}
    table={}
    tests=load("trials.csv.gz")
    trials=tests.set_index([ID,"subset","k","trial"])
    assert trials.index.is_unique and len(trials)==pred.both.sum()*5
    basis=np.exp(1j*TWO_PI*np.arange(32)/32)
    template=np.array([[0,0],[.11,.06],[.11,-.06],[.22,.12],[.22,-.12]])
    tags=["none","nominal","reverse","double","reverse_double"]
    for row in pred.itertuples():
        i,m,k=row.source_id,row.subset,row.k
        key=(row.stratum,m,k)
        if key not in draws:draws[key]=np.zeros(4096,int)
        if k==1:
            table=[fit_first(t.get(i),m=="outside",j==1) for j,t in enumerate(groups)]
        for (n,f),band,min_amp in zip(table,[3,2],[.05,.03]):
            attr=lambda name:getattr(row,name+"_"+str(band))
            assert attr("n")==n
            if f is None:
                assert not attr("supported") and not attr("strong") and np.isnan(attr("level"))
                continue
            ok,det,_,_,params=amplitude(f,k,min_amp)
            close(params,[attr(a) for a in ["level","amplitude","sigma","snr","peak"]])
            assert ok==attr("supported") and det==attr("strong")
        assert row.both==(row.supported_3 and row.supported_2)
        assert row.eligible==(row.strong_3 and row.supported_2)
        if not row.both:
            assert not row.repeat
            continue
        z=(template[:,0,None]*basis).ravel()
        w=(template[:,1,None]*basis).ravel()
        _,d3,u,_,_=amplitude(table[0][1],k,.05,z)
        _,d2,v,deleted,_=amplitude(table[1][1],k,.03,w)
        aligned=np.abs(np.angle(u/v))<=.1*TWO_PI
        positive=(deleted/u).real.min(axis=0)>0
        passed=d3&d2&aligned&positive
        close((deleted[:,0]/u[0]).real.min()/row.level_2,row.min_projection)
        assert row.repeat==passed[0]
        if d3[0] and d2[0]:
            phase=u[0]*shifts[i]**k
            hits=(np.abs(np.angle(phase/v[0]))<=.1*TWO_PI)
            hits&=(deleted[:,0,None]/phase).real.min(axis=0)>0
            draws[key]+=hits
        counts=np.array([np.ones(len(z),bool),d3,d2,passed]).reshape(4,5,32).sum(axis=2)
        for tag,col in zip(tags,counts.T):
            assert tuple(col)==tuple(trials.loc[(i,m,k,tag),["count","detected3","detected2","passed"]])
    survived=set(zip(pred.source_id[pred.repeat&(pred.subset=="outside")],
                     pred.k[pred.repeat&(pred.subset=="outside")]))
    for r in pred.itertuples():
        assert r.survives==(r.repeat and r.isolated and r.subset=="full" and (r.source_id,r.k) in survived)
    for r in load("scores.csv").itertuples():
        t=pred[(pred.stratum==r.stratum)&(pred.subset==r.subset)&(pred.k==r.k)]
        y=draws[r.stratum,r.subset,r.k]
        close([r.targets,r.train,r.strong,r.both,r.eligible,r.phase,r.repeats,r.survives,
               r.shifted_mean,r.shifted99,r.shifted_ge,r.draws],
              [len(t),t.supported_3.sum(),t.strong_3.sum(),t.both.sum(),t.eligible.sum(),
               t.phase_pass.sum(),t.repeat.sum(),t.survives.sum(),y.mean(),
               np.quantile(y,.99),(y>=r.repeats).sum(),len(y)])
    powers=tests.groupby(["stratum","subset","k","trial"],as_index=False)[
        ["count","detected3","detected2","passed"]].sum()
    assert powers.equals(load("injections.csv"))
    merged=pred.merge(load("flags.csv"),on=[ID,"stratum","isolated"],validate="m:1")
    assert len(merged)==len(pred)
    sub=tests.merge(load("flags.csv")[[ID,"audit"]],on=ID)
    assert sub.groupby(["stratum","subset","k","audit","trial"],as_index=False)[
        ["count","passed"]].sum().equals(load("flag_power.csv"))
    for row in load("audit.csv").itertuples():
        t=merged[(merged.stratum==row.stratum)&(merged.subset==row.subset)&(merged.k==row.k)]
        if row.level!="all":t=t[t[row.level]]
        assert row.n==len(t)
        for key in ["unmatched","no_digits","kept","missed"]:
            assert (t.audit==key).sum()==getattr(row,key)
        assert ((t.audit=="missed")&t.var_flg_all.str.fullmatch(r"\d{4}")).sum()==row.missed_all_digits
        for key in ["missed","kept"]:assert (t.w1_audit==key).sum()==getattr(row,"w1_"+key)
    print(len(pred),"fit pairs,",tests["count"].sum(),"trials, rotations and flag audit agree")


if __name__=="__main__":
    for name in ("forecast","validation"):
        for line in (ROOT/(name+".sha256")).read_text().splitlines():
            value,filename=line.split()
            assert sha256((ROOT/filename).read_bytes()).hexdigest()==value
    stars=load("optical.csv.gz")
    check_flags(stars,"catalog",2010.35)
    check_flags(stars,"merged",2010.5)
    check_scans(stars,"train",3)
    check_scans(stars,"test",2)
    verify_experiment()
