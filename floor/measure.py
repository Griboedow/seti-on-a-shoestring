"""Calibrate each subsequent season to each early campaign independently."""
from retrieve import ROOT,SCR,np,pd,DTYPE,R,D,hashlib,gzip,save,io
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
import astropy.units as u
from astropy.constants import c
from astropy.utils import iers
iers.conf.auto_download=False
A=pd.read_csv(ROOT.parent/'epoch/fits.csv').query("mode=='joint' and band=='rv' and not elliptic").iloc[0]

def data(band=2, folder=ROOT):
    x=[]
    for r in pd.read_csv(folder/'files.csv').itertuples():
        if r.run=='field': continue
        b=gzip.decompress((SCR/(r.query[:16]+'.csv.gz')).read_bytes())
        assert hashlib.sha256(b).hexdigest()==r.sha256
        d=pd.read_csv(io.BytesIO(b),dtype=DTYPE)
        d['run']=r.run
        x.append(d)
    d=pd.concat(x,ignore_index=True).rename(columns={'idx_in':'star'})
    v=pd.read_csv(ROOT/'controls.csv')[['star','ra','dec']].rename(columns={'ra':'a','dec':'b'})
    v.loc[-1]=[0,R,D]
    d=d.merge(v,on='star',validate='many_to_one')
    age=(d.mjd-57388.5)/365.25*(d.star==0)
    d['off']=np.hypot((d.ra-d.a)*3600*np.cos(np.radians(d.b))-.290189*age,
                     (d.dec-d.b)*3600+.788782*age)
    key='w'+str(band)
    ceiling={1:.07,2:0.}[band]
    ok=((d.off<=1.5)&(d.qual_frame>0)&(d.sso_flg==0)&(d.cc_flags.str[band-1]=='0')&
       (d.moon_masked.str[band-1]=='0')&(d[key+'sat'].between(0.,ceiling))&(d[key+'rchi2']<=5)&(d[key+'sigmpro']>0)&
       ((d.run!='neo')|(d.mjd>=56658)))
    keys=['star','run','scan_id']
    d=d[ok].sort_values('off').drop_duplicates(keys+['frame_num']).copy()
    f={1:309540.,2:171787.}[band]*10**(-.4*d[key+'mpro'])
    d['w']=1./(.4*np.log(10)*f*d[key+'sigmpro'])**2
    d['wf']=d.w*f
    z=d.groupby(keys).agg(w=('w','sum'),wf=('wf','sum'),mjd=('mjd','mean'),a=('a','first'),b=('b','first'))
    z=z.reset_index().sort_values(['star','mjd'])
    z['y']=z.wf/z.w
    z['run_id']=z.groupby('star').mjd.diff().gt(10).cumsum()
    t=Time(z.mjd.to_numpy(),format='mjd',scale='utc')
    a,b=np.radians(z[['a','b']].to_numpy().T)
    n=np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
    xyz=get_body_barycentric('earth',t).xyz.to_value(u.au).T
    bjd=t.tdb.jd+(xyz*n).sum(1)*(u.au/c).to(u.day).value
    z['phase']=((bjd-A.epoch)/A.period)%1.
    return z

def fits(scans):
    rows=[]
    for (k,name,_),d in scans.groupby(['star','run','run_id']):
        p=np.sort(d.phase.to_numpy())
        if len(p)<8 or np.diff(np.r_[p,p[0]+1.]).max()>.4: continue
        x=2*np.pi*d.phase.to_numpy()
        m=np.c_[np.ones(len(x)),np.cos(x),np.sin(x)]
        w=d.w.to_numpy()
        y=d.y.to_numpy()
        cov=np.linalg.inv(m.T@(m*w[:,None]))
        coef=cov@(m.T@(y*w))
        cov*=max(1.,np.sum(w*(y-m@coef)**2)/(len(y)-3))
        rows.append(dict(star=int(k),run=name,mjd=d.mjd.mean(),n=len(d),mean=coef[0],
                   amp=np.hypot(*coef[1:]),sine=coef[2],cosine=coef[1],
                   error=np.sqrt(cov[0,0]),floor_error=np.sqrt(cov[0,0]+cov[1,1]-2*cov[0,1])))
    d=pd.DataFrame(rows)
    epochs=d[d.star==0].sort_values('mjd')
    assert len(epochs)==23,len(epochs)
    dt=np.abs(d.mjd.to_numpy()[:,None]-epochs.mjd.to_numpy())
    d['visit']=dt.argmin(1)
    d=d[dt.min(1)<=9].copy()
    assert not d.duplicated(['star','visit']).any()
    return d

def results(d):
    t=d.pivot(index='star',columns='visit',values='mean')
    meta=pd.read_csv(ROOT/'controls.csv').set_index('star')
    rows=[]
    checks=[]
    visits=[]
    for m in (0,1):
        ids=t.index[(t.index!=0)&t[m].notna()&(t.iloc[:,2:].count(axis=1)>=10)]
        ref=t.loc[ids].iloc[:,2:].div(t.loc[ids,m],axis=0)
        f=t.loc[0,m]
        amp=d.loc[(d.star==0)&(d.visit==m),'amp'].item()
        assert len(ref)>12
        z=ref.median()
        for k,r in ref.iterrows():
            v=r/ref.drop(k).median()
            rows.append(dict(star=k,visit=m,n=v.count(),loss=1-v.median()))
        blank=np.array([r['loss'] for r in rows if r['visit']==m])
        use=meta.loc[ids]
        groups={'all':ids,'nearest':use.nsmallest(max(12,len(ids)//2),'angle').index,
                'magnitude':(use.w2mpro-7.8).abs().nsmallest(max(12,len(ids)//2)).index,
                'colour':(use.w1mpro-use.w2mpro-.19).abs().nsmallest(max(12,len(ids)//2)).index}
        for key,pool in groups.items():
            raw=ref.loc[pool]
            correction=raw.median().where(raw.count()>=10)
            target=t.loc[0].iloc[2:]/correction
            if key=='all':
                for j,v in target.items():
                    visits.append(dict(early=m,visit=j,mjd=d.loc[(d.star==0)&(d.visit==j),'mjd'].item(),
                                  stars=ref[j].count(),scale=correction[j],raw=t.loc[0,j],corrected=v))
            for part,v in [('all',target),('spring',target.iloc[::2]),('autumn',target.iloc[1::2])]:
                loss=f-v.median()
                checks.append(dict(early=m,pool=key,part=part,stars=len(pool),visits=v.count(),mean=f,
                        amplitude=amp,later=v.median(),loss=loss,ratio=loss/amp,residual=amp-loss,
                        placebo_mad=1.4826*np.median(abs(blank-np.median(blank)))*f,
                        as_large=(blank>=loss/f).sum() if key=='all' and part=='all' else np.nan))
    return pd.DataFrame(checks),pd.DataFrame(rows),pd.DataFrame(visits)

def run():
    x=data()
    d=fits(x)
    a,b,v=results(d)
    print(len(x),len(d),flush=True)
    print(a[a.pool=='all'].round(4).to_string(index=False),flush=True)
    save(d,'fits.csv')
    save(b,'placebos.csv')
    save(a,'calibration.csv')
    save(v,'visits.csv')
    save(x[x.star==0][['run','scan_id','mjd','y','w','phase']],'target.csv')

if __name__=='__main__': run()
