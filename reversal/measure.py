"""Extract simultaneous scans and map their true midpoint to the Gaia clock."""
from retrieve import np,pd,ROOT,SCR,DTYPE,hashlib,gzip,io
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from astropy.constants import c
import astropy.units as u
iers.conf.auto_download=False
AU_DAYS=(u.au/c).to(u.day).value
GRID=np.arange(56600.,60710.,.25)
ORBIT=get_body_barycentric('earth',Time(GRID,format='mjd',scale='utc')).xyz.to_value(u.au)
TARGETS=pd.read_csv(ROOT/'targets.csv',dtype={'source_id':'int64'})
F0=[0.,309540.,171787.]

def timed(d):
    mjd=d.mjd.to_numpy()
    corrected=mjd-np.where(mjd<57196.47882488,1.57,.57)/86400.
    assert GRID.min()<corrected.min()<=corrected.max()<GRID.max()
    t=Time(corrected,format='mjd',scale='utc')
    x,y,z=[np.interp(corrected,GRID,a) for a in ORBIT]
    a,b=np.radians(d.alpha),np.radians(d.delta)
    ca,sa,cb,sb=np.cos(a),np.sin(a),np.cos(b),np.sin(b)
    proj=ca*x+sa*y
    d['bjd']=t.tcb.jd+AU_DAYS*(cb*proj+sb*z)-2455197.5
    dt=(mjd-51544.5)/365.25+2000.-d.ref_epoch
    px=d.parallax.fillna(0.).clip(lower=0.)
    dx=((d.ra-d.alpha+180.)%360.-180.)*cb*3600.+(px*(-sa*x+ca*y)-dt*d.pmra)/1000.
    dy=(d.dec-d.delta)*3600.+(px*(-sb*proj+cb*z)-dt*d.pmdec)/1000.
    d['offset']=np.hypot(dx,dy)
    return d

def clean(chunk):
    body=gzip.decompress((SCR/chunk.file).read_bytes())
    assert hashlib.sha256(body).hexdigest()==chunk.sha256
    d=pd.read_csv(io.BytesIO(body),dtype=DTYPE)
    assert len(d)==chunk.rows
    if not len(d):return
    pos=TARGETS[['source_id','ra','dec','pmra','pmdec','ref_epoch','parallax']]
    d=d.merge(pos.rename(columns={'ra':'alpha','dec':'delta'}),on='source_id',validate='many_to_one')
    d=timed(d)
    d=d[d.offset<=1.5].drop_duplicates(['source_id','scan_id','frame_num'],keep=False).copy()
    keep=(d.nb==1)&(d.qual_frame>0)&(d.qi_fact==1)&(d.sso_flg==0)&~d.mjd.between(60503,60517)
    keep&=d.cc_flags.str.fullmatch('0+',na=False)&d.moon_masked.str.fullmatch('0+',na=False)
    for j in [1,2]:
        pref=f'w{j}'
        f=d[pref+'flux']
        e=d[pref+'sigflux']
        keep&=(e>0)&f.notna()&(d[pref+'sat']==0)&d[pref+'rchi2'].between(0.,5.)
        # Use the magnitude only to identify the frame's flux scale.
        # Non-detections quote an upper bound at max(flux,0) + two errors.
        normal=d[pref+'sigmpro'].notna()
        level=f.where(normal,f.clip(lower=0.)+2*e)
        zero=d[pref+'mpro']+2.5*np.log10(level.where(level>0))
        keep&=zero.notna()
        scale=F0[j]*10.**(-.4*zero)
        d[f'f{j}']=scale*f
        d[f'e{j}']=scale*e
    d=d[keep].copy()
    if not len(d):return
    group=['source_id','scan_id']
    s=d.groupby(group,as_index=False).agg(mjd=('mjd','mean'),bjd=('bjd','mean'),offset=('offset','mean'),
             f1=('f1','mean'),f2=('f2','mean'),e1=('e1','mean'),e2=('e2','mean'),frames=('mjd','size'))
    s=s.sort_values(['source_id','mjd'])
    s['visit']=s.groupby('source_id').mjd.diff().gt(3.).cumsum()
    v=s.groupby(['source_id','visit'])
    s=s[v.mjd.transform('size')>=6].copy()
    for ident,q in s.groupby('source_id'):
        if len(q)<22:continue
        f=q[['f1','f2']].to_numpy()
        e=q[['e1','e2']].to_numpy()
        mag=-2.5*np.log10(np.median(f,axis=0).clip(min=1.e-12)/np.array(F0[1:]))
        if (mag<=[8.2,7.7]).any() or (np.median(f/e,axis=0)<10.).any():continue
        med=q.groupby('visit')[['f1','f2']].transform('median').to_numpy()
        if (med<=0).any():continue
        yield ident,q,med
