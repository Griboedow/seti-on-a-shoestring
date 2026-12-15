"""Measure a conservative sustained signal across Gaia's astrometric field."""
from gaia import ROOT,SCR
import requests,hashlib,time,sys,io,zipfile
from astropy.io import fits
import numpy as np
import pandas as pd

URL = 'https://gea.esac.esa.int/data-server/data'
def save(d,k):
    d.to_csv(ROOT/k,index=False,lineterminator='\n',float_format='%.16g')

def fetch(ids):
    names = ','.join(map(str,ids))
    key = hashlib.sha256(names.encode()).hexdigest()[:16]
    path = SCR/f'ccds_{key}.fits'
    if not path.exists():
        q = dict(VALID_DATA='false',ID=names,RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',
                 FORMAT='fits',RETRIEVAL_TYPE='EPOCH_PHOTOMETRY_CCD',USE_ZIP_ALWAYS='true')
        for trial in range(4):
            try:
                time.sleep(2+20*trial)
                r = requests.get(URL,params=q,timeout=(22,360))
                r.raise_for_status()
                with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                    fs = [v for v in z.namelist() if v.lower().endswith('.fits')]
                    assert len(fs)==1,z.namelist()[:3]
                    data = z.read(fs[0])
                    assert data.startswith(b'SIMPLE')
                    path.write_bytes(data)
                break
            except (requests.RequestException,zipfile.BadZipFile) as e:
                print(trial,type(e).__name__,flush=True)
                if trial==3:
                    raise
    return path

def selected():
    q = pd.read_csv(ROOT/'overlap.csv')
    peak = q.phot_g_mean_mag-2.5*np.log10(1+q.relative_flux_g)
    return q[(q.relative_flux_rp>0)&(q.relative_flux_g>0)&(peak>12.5)&q.bp_rp.between(-.2,3.5)
             &q.proxy.notna()&(q.edge>12)].head(256)

def summarize(d,r):
    ts = np.array([np.nanmedian(v) if np.isfinite(v).any() else np.nan for v in d['af_obs_time']])
    if not np.isfinite(ts).any():
        return dict(reason='no times')
    i = np.nanargmin(abs(ts-r.flares_time))
    delay = (ts[i]-r.flares_time)*86400.
    if abs(delay)>45:
        return dict(reason='no transit',delay_sec=delay)
    base = []
    for j,f in enumerate(d['af_flux']):
        finite = f[np.isfinite(f)&(f>0)]
        if len(finite)>=6 and abs(ts[j]-ts[i])>1.:
            base.append(np.median(finite))
    if len(base)<15:
        return dict(reason='few visits')
    f0 = np.median(base)
    scatter = 1.4826*np.median(np.abs(np.asarray(base)-f0))
    upper = f0+3*scatter
    a = d[i]
    t,f,e = [np.asarray(a[k],dtype=float) for k in ('af_obs_time','af_flux','af_flux_error')]
    acq = np.asarray(a['ccd_acq_flags'],dtype=int)[1:10]
    flag = np.asarray(a['phot_ccd_proc_flags'])[1:10]
    good = np.isfinite(t+f+e)&(e>0)&((acq&0xBF)==0)&np.isin(flag,[0,128])
    info = dict(transit_id=str(a['transit_id']),delay_sec=delay,quiet=f0,scatter=scatter,
                visits=len(base),usable=good.sum(),mean_excluded=(good&(flag==128)).sum(),centre=np.nanmedian(f)/f0-1)
    choices = []
    for k in range(len(t)-6):
        w = slice(k,k+7)
        dt = np.diff(t[w])*86400
        if good[w].all() and (abs(dt-4.86)<.15).all():
            choices.append((float(np.min((f[w]-2*e[w])/upper-1)),k))
    if not choices:
        return dict(reason='no continuous run',**info)
    floor,k = max(choices)
    strict = [v for v,j in choices if (flag[j:j+7]==0).all()]
    info['strict_floor'] = min(max(strict),r.relative_flux_g) if strict else np.nan
    lo,hi = ((t[[k,k+6]]-r.flares_time)*86400.).tolist()
    floor = min(floor,r.relative_flux_g)
    estimate = min(.2*floor,.6*r.relative_flux_rp)
    c = r.bp_rp
    mag = r.phot_g_mean_mag-.00522555*c**3+.0891337*c**2-.633923*c+.0324473
    rate = 10**(.4*(20.44-mag))
    excess = .5*rate*estimate*20/1800
    return dict(reason='predict' if estimate>0 else 'weak',**info,lo_sec=lo,hi_sec=hi,
             floor=floor,fraction=estimate,tmag=mag,rate=rate,forecast=excess,rank=excess/np.sqrt(rate+2000.))

def run():
    q = selected()
    ids = q.source_id.unique()
    rows = []
    meta = []
    batches = [ids[k:k+4] for k in range(0,len(ids),4)]
    if '--get' in sys.argv:
        from concurrent.futures import ThreadPoolExecutor,as_completed
        # The order of network retrieval cannot change the ranking.
        with ThreadPoolExecutor(2) as pool:
            jobs = {pool.submit(fetch,b):j for j,b in enumerate(batches)}
            for done in as_completed(jobs):
                j = jobs[done]
                if done.exception():
                    print(j,type(done.exception()).__name__,flush=True)
                else:
                    print(time.strftime('%H:%M:%S',time.gmtime()),j,done.result().name,flush=True)
        return
    for k,group in enumerate(batches):
        path = fetch(group)
        with fits.open(path,memmap=False) as hd:
            d = hd[1].data
            # Convert heap-backed arrays before selecting a subset of rows.
            for field in ('af_obs_time','af_flux','af_flux_error','ccd_acq_flags','phot_ccd_proc_flags'):
                _ = d[field]
            actual = set(d['source_id'])
            assert actual.issubset(set(group))
            print(k,len(group),len(actual),len(d),flush=True)
            meta.append(dict(file=path.name,requested=len(group),returned=len(actual),visits=len(d),
                             sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
            for r in q[q.source_id.isin(group)].itertuples():
                ix = np.flatnonzero(d['source_id']==r.source_id)
                result = summarize(d[ix],r) if len(ix) else dict(reason='missing')
                rows.append(dict(source_id=r.source_id,event=r.event,**result))
        if '--one' in sys.argv:
            print(pd.DataFrame(rows).reason.value_counts())
            return
    a = pd.DataFrame(rows)
    print(a.reason.value_counts())
    z = q.merge(a,on=['source_id','event'],validate='one_to_one')
    p = z[z.reason=='predict'].sort_values(['rank','source_id'],ascending=[False,True]).head(64)
    print(p[['source_id','tmag','floor','forecast','rank']].head())
    save(a,'sequence.csv')
    save(pd.DataFrame(meta),'ccd_files.csv')
    save(p,'predictions.csv')

if __name__ == '__main__':
    run()
