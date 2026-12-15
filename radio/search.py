"""Search for an intermittent, approximately constant oscillator co-moving with 3I.
Archive rows are detections, not independent signals. No flux limit is inferred.
"""
from pathlib import Path
import numpy as np, pandas as pd
import requests,json
from astropy.time import Time
from scipy.spatial import cKDTree
ROOT=Path(__file__).resolve().parent
C=299792.458
def data():
    ar=[]
    for m in ['11','12']:
        with np.load(ROOT/f'hits{m}.npz') as f:
            a=pd.DataFrame({k:f[k] for k in ['beam','frequency','driftRate','tstart','tsamp','numTimesteps','ra','dec']})
            a['snr']=f['snr'].astype('f4')
            a['month']=int(m)
            a['row']=np.arange(len(a))
            ar.append(a)
    d=pd.concat(ar,ignore_index=True)
    mask=(d.beam==0)&(d.dec>-9)
    assert mask.sum()==sum(json.loads((ROOT/f'metadata{m}.json').read_text())['pointings']['Atlas'] for m in [11,12])
    b=d[mask].copy()
    # Group by actual observation, allowing the recorded few-second lag of backend nodes.
    ts=np.unique(d.tstart)
    scan=np.r_[0,np.cumsum(np.diff(ts)>100/86400)]
    d['scan']=scan[np.searchsorted(ts,d.tstart)]
    b['scan']=d['scan'][mask]
    b['duration']=b.tsamp*b.numTimesteps
    scans=b.groupby('scan').agg(mjd=('tstart','median'),duration=('duration','median'),ra=('ra','first'),dec=('dec','first'),hits=('row','size'))
    scans['nbeam']=d.groupby('scan').beam.nunique()
    # Distance to a simultaneous hit in another beam. A strict exclusion is intentional.
    for i,chunk in b.groupby('scan'):
        other=np.sort(d.loc[(d.scan==i)&(d.beam!=0),'frequency'].to_numpy())
        f=chunk.frequency.to_numpy()
        if len(other):
            u=np.searchsorted(other,f)
            offset=np.minimum(abs(other[(u-1).clip(0)]-f),abs(other[u.clip(max=len(other)-1)]-f))*1.e6
        else: offset=np.full(len(f),np.nan)
        b.loc[chunk.index,'off_hz']=offset
    return b,scans
def horizons(s):
    # Observed range rate, positive receding, at start and end of every scan.
    times=np.c_[s.mjd,s.mjd+s.duration/86400].ravel()+2400000.5
    p=dict(format='json',COMMAND="'DES=3I;'",CENTER="'coord@399'",COORD_TYPE="'GEODETIC'",SITE_COORD="'21.44389,-30.71106,1.0866'",QUANTITIES="'1,20,39'",TLIST="'"+','.join(f'{x:.10f}' for x in times)+"'",CSV_FORMAT="'YES'",ANG_FORMAT="'DEG'",EXTRA_PREC="'YES'",TIME_DIGITS="'FRACSEC'")
    lines=[]
    for j in range(0,len(times),20):
        p['TLIST']="'"+','.join(f'{x:.10f}' for x in times[j:j+20])+"'"
        path=ROOT/f'horizons_{j}.json'
        if not path.exists():
            r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=p,timeout=60)
            r.raise_for_status()
            assert '$$SOE' in r.json()['result'],r.text[:500]
            path.write_text(json.dumps(dict(query=p,response=r.json()),indent=2))
        rec=json.loads(path.read_text())
        assert rec['query']==p
        lines.extend([x.split(',') for x in rec['response']['result'].split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()])
    rv=np.array([float(x[6]) for x in lines]).reshape(-1,2)
    s['utc']=[x[0].strip() for x in lines[::2]]
    s['v_kms']=rv[:,0]
    s['a_kms2']=(rv[:,1]-rv[:,0])/s.duration
    s['sig3_kms']=[float(x[8]) for x in lines[::2]]
    s['jpl_ra']=[float(x[3]) for x in lines[::2]]
    s['jpl_dec']=[float(x[4]) for x in lines[::2]]
    s['header_sep_arcmin']=60*np.hypot((s.ra*15-s.jpl_ra)*np.cos(np.deg2rad(s.dec)),s.dec-s.jpl_dec)
    return s
def pairs(b,within=8.,across=50.):
    b=b.reset_index(drop=True)
    a=b.corr_hz.to_numpy()
    si=b.scan.to_numpy()
    day=b.tstart.to_numpy().astype(int)
    i,j=cKDTree(a[:,None]).query_pairs(across,output_type='ndarray').T
    good=(si[i]!=si[j]) & ((day[i]!=day[j]) | (abs(a[i]-a[j])<=within))
    i,j=i[good],j[good]
    return pd.DataFrame(dict(row1=b.row.to_numpy()[i],row2=b.row.to_numpy()[j],scan1=si[i],scan2=si[j],diff_hz=abs(a[i]-a[j]),rest1_hz=a[i],rest2_hz=a[j],crossday=day[i]!=day[j]))
def main():
    b,s=data()
    s=horizons(s)
    b=b.join(s[['mjd','v_kms','a_kms2','nbeam']],on='scan')
    b['freq_hz']=b.frequency*1e6
    v=b.v_kms+(b.tstart-b.mjd)*86400*b.a_kms2
    b['corr_hz']=b.freq_hz/(1-v/C)
    b['expected']=-b.corr_hz*b.a_kms2/C
    b['resid']=abs(b.driftRate-b.expected)
    b['clean']=(b.off_hz>6)
    b['missing_off']=b.nbeam==1
    # >=2 drift bins for typical 5-min integration, wider for partial integrations.
    b['match']=b.resid<=np.maximum(.012,3*(8/b.tsamp)/b.duration)
    keep=b[b.match].copy()
    for col in ['match','clean','missing_off']: s[col]=b.groupby('scan')[col].sum()
    s['match_clean']=b[b.clean&b.match].groupby('scan').size().reindex(s.index,fill_value=0)
    s.to_csv(ROOT/'scans.csv')
    keep.to_csv(ROOT/'slope_matches.csv',index=False)
    print(s[['utc','nbeam','hits','match','match_clean','header_sep_arcmin','v_kms','a_kms2']].round(6).to_string())
    out={}
    for key,sub in [('all',keep),('no_veto_or_clean',keep[keep.clean|keep.missing_off]),('clean',keep[keep.clean])]:
        p=pairs(sub)
        p.sort_values('diff_hz').to_csv(ROOT/f'pairs_{key}.csv',index=False)
        out[key]=dict(rows=len(sub),pairs=len(p),crossday=int(p.crossday.sum()),scans=int(sub.scan.nunique()))
        print(key,out[key],p.head(5).to_string())
    print('total/protected',len(b),sum(~b.missing_off))
    (ROOT/'counts.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__': main()

