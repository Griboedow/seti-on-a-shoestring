"""Receiver acceleration and OFF-pointing veto for intermittent stellar lines."""
import numpy as np,pandas as pd, json,sys,io
import astropy.units as u
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
from prepare import ROOT,STEP,SIZE
iers.conf.auto_download=False
C=299792.458
GBT=EarthLocation.from_geodetic(-79.839835*u.deg,38.433121*u.deg,807.43*u.m)
def observations(preview=False):
    files=sorted((ROOT/'reduced').glob('*.npz'))
    if not preview: assert len(files)==(SIZE+STEP-1)//STEP
    n=0; allobs=[]; hashes=[]
    arrays={}
    for file in files:
        with np.load(file) as z:
            meta=pd.DataFrame(json.loads(z['obs'].item()))
            k=z['idx']
            edges=np.r_[0,np.flatnonzero(np.diff(k))+1]
            assert np.array_equal(k[edges],np.arange(len(meta)))
            meta['start']=edges+n
            meta['row']=edges+int(z['start'])
            if not preview: assert int(z['start'])==n
            hashes.append([file.name,int(z['start']),len(k),z['sha256'].item()])
            n+=len(k)
            allobs.append(meta)
    if not preview: assert n==28858709
    print('archive',len(files),'blocks,',n,'rows',flush=True)
    m=pd.concat(allobs,ignore_index=True)
    cols=['run','mjd','name','status']
    m=m.loc[m[cols].ne(m[cols].shift()).any(axis=1)].reset_index(drop=True)
    m['stop']=np.r_[m.start.to_numpy()[1:],n]
    m['on']=m.status.str.startswith('A')
    m['hip']=pd.to_numeric(m.name.str.extract(r'^HIP(\d+)$',expand=False))
    raw=(ROOT/'xhip.tsv').read_text(encoding='utf-8')
    lines=[x for x in raw.splitlines() if x and not x.startswith('#')]
    cat=pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t',na_values=['',' '],skipinitialspace=True)
    m=m.join(cat.set_index('HIP'),on='hip')
    sky=SkyCoord(m.ra.tolist(),m.dec.tolist(),frame='icrs',unit=(u.hourangle,u.deg))
    m['ra_deg']=sky.ra.deg
    m['dec_deg']=sky.dec.deg
    m['offset_arcmin']=sky.separation(SkyCoord(m.RAJ2000.to_numpy()*u.deg,m.DEJ2000.to_numpy()*u.deg)).arcmin
    t=Time(m.mjd.to_numpy(),format='mjd',scale='utc')
    def vcorr(time):
        return sky.radial_velocity_correction(kind='heliocentric',obstime=time,location=GBT).to_value(u.km/u.s)
    m['vobs']=vcorr(t)
    m['aobs']=(vcorr(t+300*u.s)-m.vobs)/300
    m['reliable']=m.on & m.RV.notna() & (m.e_RV<=1.0) & (m.offset_arcmin<5)
    print('ON',m.on.sum(),m[m.on].name.nunique(),'unique, HIP/RV',m[m.on&m.RV.notna()].name.nunique(),'qualified',m[m.reliable].name.nunique(),flush=True)
    for k,dtype in [('freq','int32'),('drift','float32'),('snr','float32')]:
        ar=np.empty(n,dtype=dtype)
        pos=0
        for file in files:
            with np.load(file) as z:
                block=z[k]; ar[pos:pos+len(block)]=block; pos+=len(block)
        arrays[k]=ar
    return m,arrays,hashes
def nearest(sorted_values,x):
    i=np.searchsorted(sorted_values,x)
    return np.minimum(abs(sorted_values[np.maximum(0,i-1)]-x),abs(sorted_values[np.minimum(i,len(sorted_values)-1)]-x))
def search(preview=False):
    m,a,hashes=observations(preview)
    freq=a['freq']; drift=a['drift']; snr=a['snr']
    groups=[]; stats={'archive_rows':len(freq),'on_rows':int((m.stop-m.start)[m.on].sum()),'on_scans':int(m.on.sum()),'on_names':int(m[m.on].name.nunique()),'rv_names':int(m[m.on&m.RV.notna()].name.nunique()),'qualified_names':int(m[m.reliable].name.nunique()),'qualified_rows':0,'slope_rows':0,'local_clean_rows':0}
    m['off_count']=0
    off_all=np.sort(np.concatenate([freq[q.start:q.stop] for q in m[~m.on].itertuples()]))
    for i,r in m[m.reliable].iterrows():
        off=m[(m.run==r.run)&(~m.on)&((m.mjd-r.mjd).abs()<1900/86400)]
        m.loc[i,'off_count']=len(off)
        if len(off)<2:continue
        ix=np.arange(r.start,r.stop)
        stats['qualified_rows']+=len(ix)
        pred=freq[ix]*r.aobs/C
        base=(snr[ix]>=25)&(drift[ix]!=0)&(freq[ix]>=1100000000)&(freq[ix]<1900000000)
        good=(abs(drift[ix]-pred)<.018)&base
        # Also test isolated lines at any nonzero slope.
        use=np.flatnonzero(base&~good)
        rare=freq[ix[use]]
        keep_rare=(np.searchsorted(off_all,rare+5000,side='right')-np.searchsorted(off_all,rare-5000))<=5
        stats['slope_rows']+=int(good.sum())
        good[use[keep_rare]]=True
        ix=ix[good]
        if len(ix)==0: continue
        offreq=np.sort(np.concatenate([freq[q.start:q.stop] for q in off.itertuples()]))
        dist=nearest(offreq,freq[ix])
        keep=dist>600
        ix=ix[keep]
        if len(ix)==0:continue
        groups.append(pd.DataFrame(dict(row=r.row+ix-r.start,scan=i,freq=freq[ix],drift=drift[ix],snr=snr[ix],offdist=dist[keep])))
    hits=pd.concat(groups,ignore_index=True).join(m[['mjd','name','run','status','vobs','aobs','RV','e_RV','q_RV']],on='scan')
    hits['predicted_drift']=hits.freq*hits.aobs/C
    # Global OFF activity in the receiver frame, independent of target RV.
    offfreq=off_all
    for radius in [600,5000,50000]:
        hits[f'off{radius}']=np.searchsorted(offfreq,hits.freq+radius,side='right')-np.searchsorted(offfreq,hits.freq-radius)
    hits['quiet']=(hits.off600==0)&(hits.off5000<=5)
    hits['matched']=abs(hits.drift-hits.predicted_drift)<.018
    hits=hits[hits.quiet|hits.matched].copy()
    hits['helio_hz']=hits.freq/(1+hits.vobs/C)
    hits['rest_hz']=hits.helio_hz*(1+hits.RV/C)
    stats['quiet_rows']=int(hits.quiet.sum())
    stats['quiet_names']=int(hits[hits.quiet].name.nunique())
    stats['local_clean_names']=int(hits[hits.matched].name.nunique())
    stats['local_clean_rows']=int(hits.matched.sum())
    stats['intersection_rows']=int((hits.matched&hits.quiet).sum())
    stats['eligible_names']=int(m[m.reliable&(m.off_count>=2)].name.nunique())
    stats['off_rows']=len(offfreq)
    stats['off_scans']=int((~m.on).sum())
    print(stats,flush=True)
    prefix='preview_' if preview else ''
    m.to_csv(ROOT/(prefix+'scans.csv'),index=False)
    hits.to_csv(ROOT/(prefix+'selected.csv'),index=False)
    (ROOT/(prefix+'counts.json')).write_text(json.dumps(stats,indent=2))
    if not preview:
        pd.DataFrame(hashes,columns=['block','first_row','rows','record_sha256']).to_csv(ROOT/'blocks.csv',index=False)
if __name__=='__main__':search('--preview' in sys.argv)


