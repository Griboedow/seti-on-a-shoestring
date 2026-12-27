"""Test both minima at the original Gaia phases in paired Palomar exposures."""
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
from scipy.sparse import csr_matrix
from cones import ROOT,SCR,SITES,SID
from retrieve import Time,pd,np

iers.conf.auto_download=False
POS=EarthLocation.from_geodetic(-116.863,33.357,1706.)
N=2000


def data(label):
    ra,dec=SITES[label]
    d=pd.read_csv(SCR/f'{label}.csv')
    d=d[(d.catflags==0)&d.mag.between(12.5,21,inclusive='neither')&
        (d.magerr>0)&(d.magerr<=.1)&d.filtercode.isin(['zg','zr'])]
    keep={}
    for (field,band,oid),g in d.groupby(['field','filtercode','oid']):
        sep=3600*np.hypot((g.ra.median()-ra)*np.cos(np.deg2rad(dec)),g.dec.median()-dec)
        if sep>1.5 or len(g)<30:
            continue
        key=field,band
        if key not in keep or (sep,-len(g))<keep[key][0]:
            a=g[['expid','field','oid','filtercode','mjd','exptime','mag']].copy()
            a['residual']=a.mag-a.mag.median()
            keep[key]=((sep,-len(g)),a)
    b=pd.concat([g for _,g in keep.values()]).sort_values('expid')
    assert b.expid.is_unique
    t=Time(b.mjd.to_numpy()+b.exptime.to_numpy()/172800.,format='mjd',scale='utc',location=POS)
    b['tcb']=(t.tdb+t.light_travel_time(SkyCoord(*SITES['neighbor'],unit='deg'))).tcb.jd-2455197.5
    b['site']=label
    return b


def phase_model():
    d=pd.read_csv(ROOT/'nearby.csv').query('key_id==398701')
    row=d[d.source_id==SID].iloc[0]
    return (row.reference_time,row.frequency,row.derived_primary_ecl_phase,
            row.derived_secondary_ecl_phase)


def sample(d,band):
    d=d[d.filtercode==band]
    c=d[d.site=='central']
    m=d[d.site=='neighbor']
    p=c.merge(m,on='expid',suffixes=('_c','_m')).sort_values('mjd_m')
    assert (p.mjd_m==p.mjd_c).all()
    ref,f,p1,p2=phase_model()
    x=((p.tcb_m.values-ref)*f-p1)%1
    return p,x,(p2-p1)%1


def dist(x):
    return abs((x+.5)%1-.5)


def masks(ph,second):
    return [dist(ph)<=.012,dist(ph-second)<=.012,
            (dist(ph-.25)<=.04)|(dist(ph+.25)<=.04)]


def grouped(use,y,day):
    _,index,n=np.unique(day[use],return_inverse=True,return_counts=True)
    return np.bincount(index,weights=y[use])/n


def operator(mask,day):
    # Sparse equal-date weights for each shifted window.
    i,j=np.nonzero(mask)
    keys,ids,sizes=np.unique(i*(day.max()+1)+day[j],return_inverse=True,return_counts=True)
    n=np.bincount(keys//(day.max()+1),minlength=len(mask))
    return csr_matrix((1/(n[i]*sizes[ids]),(i,j)),shape=mask.shape),n


def recovery(x,day,second,y):
    # 128 uniform injections have eight distinct relative origins on a 2000-point grid.
    control=[]
    for offset in range(8):
        s=np.arange(N)/N+offset/128
        windows=masks(x[None,:]-s[:,None],second)
        (a,na),(b,nb),(c,nc)=[operator(w,day) for w in windows]
        ok=(na>=6)&(nb>=6)&(nc>=20)
        ma,mb=a-c,b-c
        for j in range(0,N,125):
            z=y+.12*(windows[0][j]|windows[1][j])
            score=np.minimum(ma@z,mb@z)
            supported=ok[j] and ok.sum()>=500
            rank=np.mean(score[ok]>=score[j]-1e-12) if supported else np.nan
            checks=[]
            for w in windows[:2]:
                dip=grouped(w[j],z,day)
                quad=grouped(windows[2][j],z,day)
                good=(len(dip)>1 and len(quad)>0 and
                      np.mean(np.sort(dip)[:-1])-quad.mean()>=.03)
                checks.append(good)
            control.append(dict(shift=s[j],supported=bool(supported),rank=rank,
                                recovered=bool(rank<=.05 and score[j]>=.03 and all(checks))))
        if offset==0:
            real=np.minimum(ma@y,mb@y)
            base=pd.DataFrame(dict(shift=s,n1=na,n2=nb,nq=nc,statistic=real,supported=ok))
            print('Observed',ok.sum(),real[0],np.mean(real[ok]>=real[0]-1e-12) if ok[0] else None)
    return base,pd.DataFrame(control).sort_values('shift')


def analyze(d):
    rows,profile,trial,sensitivity=[],[],[],[]
    for band in ['zr','zg']:
        p,x,sec=sample(d,band)
        day=np.floor(p.mjd_m.to_numpy()).astype(int)
        day-=day.min()
        c,m=p.residual_c.values,p.residual_m.values
        y=m-c
        w=masks(x,sec)
        print(band,len(p),'secondary offset',sec)
        base,power=recovery(x,day,sec,y)
        trial.append(base.assign(band=band))
        sensitivity.append(power.assign(band=band))
        def avg(use,v):
            return grouped(use,v,day).mean() if use.any() else np.nan
        for j,name in enumerate(['primary','secondary']):
            dip=grouped(w[j],y,day)
            q=avg(w[2],y)
            row=dict(band=band,eclipse=name,n=len(p),dates=len(dip),
                     reference_dates=len(np.unique(day[w[2]])),central=avg(w[j],c)-avg(w[2],c),
                     neighbor=avg(w[j],m)-avg(w[2],m),differential=avg(w[j],y)-q,
                     delete=np.mean(np.sort(dip)[:-1])-q if len(dip)>1 else np.nan)
            for era,mask in [('early',day<np.median(day)),('late',day>=np.median(day))]:
                row[era]=avg(w[j]&mask,y)-avg(w[2]&mask,y)
            rows.append(row)
            for k in range(-2,3):
                use=dist(x-j*sec-k*.012)<.006
                profile.append(dict(band=band,eclipse=name,offset=k*.012,
                                    days=len(np.unique(day[use])),differential=avg(use,y)-q))
        print(power[['supported','recovered']].sum())
    a=pd.DataFrame(rows)
    print(a.round(5).to_string(index=False))
    for f,b in [('positions',a),('profile',pd.DataFrame(profile)),
                ('shifts',pd.concat(trial)),('recover',pd.concat(sensitivity))]:
        b.to_csv(ROOT/(f+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    d=pd.concat([data(name) for name in SITES])
    d.to_csv(ROOT/'ztf.csv.gz',index=False,compression={'method':'gzip','mtime':0},float_format='%.16g')
    analyze(pd.read_csv(ROOT/'ztf.csv.gz'))
