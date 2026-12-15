"""Check later SPHEREx data against the fixed binary ephemeris and 2010 phase."""
from fit import ROOT,SCR,pos,plan
import numpy as np,pandas as pd,sys,json
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.constants import c
from astropy import units as u
T0=2458357.72859
P=.30992678
PEAK=.95
def bjd(t):
    x=Time(t,format='mjd',scale='utc')
    earth=get_body_barycentric('earth',x).xyz.to_value('au')
    a,d=np.deg2rad(pos(2026.,False))
    vec=np.array([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
    return x.tdb.jd+(vec@earth)/c.to_value(u.au/u.day)
def channels():
    # Nominal detector channels are distributed approximately uniformly
    # in log wavelength. Use the actual DR1 spectral table from the archive.
    p=ROOT/'channels.csv'
    if not p.exists():
        from astropy.io import fits
        import requests,io
        u0='https://irsa.ipac.caltech.edu/ibe/data/spherex/dr1/hips5_cube/hips_20261026/Norder5/Dir0/Npix3941_cube.fits'
        r=requests.get(u0,headers={'Range':'bytes=320898240-320909759'},timeout=90)
        r.raise_for_status()
        assert r.status_code==206 and len(r.content)==11520
        b=io.BytesIO()
        fits.PrimaryHDU().writeto(b)
        x=fits.getdata(io.BytesIO(b.getvalue()+r.content),1)
        w=x['WAVELENGTH'].astype(float)
        assert len(w)==102
        pd.DataFrame(dict(channel=np.arange(102),micron=w)).to_csv(p,index=False)
    return pd.read_csv(p).micron.values
def design(d,mode):
    visits=pd.get_dummies(d.season,dtype=float).to_numpy()
    k=(d.wave-d.wave.mean()).values/d.wave.std()
    cols=[visits]
    if mode=='channel':
        cols.append(pd.get_dummies(d.channel,dtype=float).to_numpy())
    elif mode=='smooth':
        cols.extend(visit*k[:,None]**j for j in [1,2,3] for visit in [visits])
    else:raise ValueError(mode)
    return np.column_stack(cols)
def residualizer(x):
    return np.eye(len(x))-x@np.linalg.pinv(x)
def fit(d,y,mode):
    x=design(d,mode)
    projector=residualizer(x)
    f=np.cos(2*np.pi*(d.phase.values-PEAK))
    unit=projector@f
    den=np.dot(unit,unit)
    rank=np.linalg.matrix_rank(x)
    if den<.1 or len(d)-rank<5:return {}
    beta=(unit@y)/den
    rem=projector@y-beta*unit
    # Descriptive standard errors for both independent pixels and a cluster
    # covariance over orbit-separated groups of spectral images.
    iid=np.sqrt(rem@rem/(len(d)-rank-1)/den)
    grouping=d.visit.to_numpy()
    scores=np.bincount(grouping,weights=unit*rem)
    clusters=len(np.unique(grouping))
    cluster=np.sqrt(np.sum(scores**2))/den*np.sqrt(clusters/max(1,clusters-1))*np.sqrt((len(d)-1)/(len(d)-rank-1))
    alt=np.column_stack([np.cos(2*np.pi*(d.phase.values-a)) for a in [.90,.92,.95,.98,1.]])
    test=projector@alt
    bb=(test.T@y)/np.sum(test**2,axis=0)
    # Sensitivity to alternative periods close to the binary period. No
    # period is selected from these diagnostics. Keep the 2010 phase origin.
    periods=np.linspace(.94,1.06,121)*P
    t=d.bjd.to_numpy()
    template=np.cos(2*np.pi*((t[:,None]-T0)/periods-PEAK))
    alt=projector@template
    nearby=(alt.T@y)/np.sqrt(np.sum(alt*alt,axis=0))
    drops=[]
    for group in np.unique(grouping):
        ix=grouping!=group
        q=residualizer(x[ix])
        u=q@f[ix];a=u@u
        if a>.1:drops.append((u@y[ix])/a)
    inj=unit@np.log1p(.057*f)/den
    return dict(n=len(d),rank=rank,df=len(d)-rank-1,clusters=clusters,support=den,
            channel_power_fraction=den/(f@f),max_leverage=float(np.max(unit*unit)/den),coefficient=beta,
            se_independent=iid,se_cluster=cluster,drop_min=min(drops) if drops else np.nan,
            drop_max=max(drops) if drops else np.nan,inject_response=inj,phase_min=min(bb),phase_max=max(bb),
            nearby_greater=int((nearby>=nearby[60]-1e-10).sum()),n_frequencies=len(periods))
def prepare(d):
    d=d[d.accepted].sort_values('mjd').copy().reset_index(drop=True)
    d['bjd']=bjd(d.mjd.values)
    d['phase']=((d.bjd-T0)/P)%1
    d['season']=np.searchsorted([61020.,61200.],d.mjd)
    d['visit']=(d.mjd.diff()>.04).cumsum()
    w=channels()
    d['channel']=np.argmin(abs(d.wave.to_numpy()[:,None]-w),axis=1)
    return d
def main():
    d=prepare(pd.read_csv(ROOT/'fits.csv'))
    rows=[]
    for det,g in d.groupby('det'):
        for label in ['all','dr1','qr3']:
            v=g if label=='all' else g[g.release==label]
            if len(v)<8:continue
            for source in ['star','west','ratio']:
                ok=v[(v.west_mJy>0)] if source!='star' else v
                if len(ok)<8:continue
                flux={'star':ok.star_mJy,'west':ok.west_mJy,'ratio':ok.star_mJy/ok.west_mJy}[source].to_numpy()
                for mode in ['channel','smooth']:
                    out=fit(ok,np.log(flux),mode)
                    if out:rows.append(dict(detector=det,sample=label,source=source,mode=mode,**out))
    table=pd.DataFrame(rows)
    table.to_csv(ROOT/'phase_fits.csv',index=False)
    d[['key','det','bjd','season','visit','phase','channel','wave','star_mJy','west_mJy','fixed_mJy']].to_csv(ROOT/'phase_inputs.csv',index=False)
    print(table.query('detector==6 and sample=="all"')[['source','mode','n','coefficient','se_cluster','drop_min','drop_max','inject_response']].round(5).to_string(index=False))
if __name__=='__main__':main()
