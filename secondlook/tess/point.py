"""Static host selection, followed by public Gaia DR4 epoch photometry."""
from concurrent.futures import ThreadPoolExecutor
import zipfile
from astropy.io import fits
from retrieve import ROOT,SCR,Time,pd,np,requests,hashlib,time,io

URL = 'https://gea.esac.esa.int/data-server/data'
BITS = sum(1 << i for i in [1,3,5,8])


def choose(metric='sep'):
    t = pd.read_csv(ROOT/'targets.csv').query("group=='FA' and period>0")
    h = pd.read_csv(ROOT/'hosts_sky.csv.gz')
    h = h.rename(columns={'ra':'g_ra','dec':'g_dec','pmra':'g_pmra','pmdec':'g_pmdec'})
    a = h.merge(t,on='key_id')
    x = (a.g_ra-a.ra)*3600*np.cos(np.deg2rad(a.dec))
    y = (a.g_dec-a.dec)*3600
    dt = (2000-a.ref_epoch)/1000
    a['static'] = np.hypot(x,y)
    a['sep'] = np.hypot(x+dt*a.g_pmra.fillna(0), y+dt*a.g_pmdec.fillna(0))
    a['moving'] = a.g_pmra.notna() & a.g_pmdec.notna()
    a['discrepant'] = abs(a.phot_g_mean_mag-a.tmag) > 2
    m = a[a[metric]<=2].sort_values(['key_id',metric,'source_id'])
    m['neighbors'] = m.groupby('key_id').key_id.transform('size')
    hosts = m.drop_duplicates('key_id')
    hosts = hosts[['key_id','toi','source_id','g_ra','g_dec','g_pmra','g_pmdec',
                   'moving','phot_g_mean_mag','sep','static','neighbors','discrepant']]
    hosts.to_csv(ROOT/('selection.csv' if metric=='sep' else 'static.csv'),index=False,float_format='%.13g')
    print(len(t),len(hosts),hosts.source_id.nunique(),hosts.discrepant.sum(),
          (hosts.neighbors>1).sum(),len(a.loc[a.static<=2].key_id.unique()),flush=True)
    return hosts


def fetch(ids):
    names=','.join(map(str,ids))
    key=hashlib.sha256(names.encode()).hexdigest()[:14]
    file=SCR/(key+'.zip')
    params=dict(VALID_DATA='false', ID=names, RELEASE='Gaia DR4',
                DATA_STRUCTURE='DATAMODEL_GAIA', FORMAT='fits', RETRIEVAL_TYPE='EPOCH_PHOTOMETRY',
                USE_ZIP_ALWAYS='true')
    if not file.exists():
        for trial in range(3):
            try:
                print('Request',key,len(ids),time.strftime('%T',time.gmtime()),flush=True)
                r=requests.get(URL,params=params,timeout=(22,405))
                r.raise_for_status()
                with zipfile.ZipFile(io.BytesIO(r.content)) as archive:
                    assert archive.testzip() is None
                file.write_bytes(r.content)
                break
            except (requests.RequestException,zipfile.BadZipFile) as exc:
                print(type(exc).__name__,len(ids),flush=True)
                if trial==2:
                    raise
                time.sleep(8+trial*18)
    chunks=[]
    with zipfile.ZipFile(file) as archive:
        for name in archive.namelist():
            if not name.endswith('.fits'):
                continue
            data=fits.getdata(io.BytesIO(archive.read(name)),1)
            assert set(data['source_id']) <= set(ids)
            cols=['source_id','transit_id','g_obs_time','g_flux','bp_flux','rp_flux',
                  'transit_acq_flags']
            d=pd.DataFrame({c:data[c].astype(data[c].dtype.newbyteorder('=')) for c in cols})
            flags=np.stack(data['phot_ccd_proc_flags'])
            for j in range(1,12):
                d[f'flag{j}']=flags[:,j].astype('int64')
            chunks.append(d)
    d=pd.concat(chunks)
    print('Received',key,d.source_id.nunique(),len(ids),len(d),flush=True)
    return dict(batch=key,sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                ids=names,returned=d.source_id.nunique(),rows=len(d)), d


def collect(t):
    ids=sorted(t.source_id.unique())
    with ThreadPoolExecutor(2) as pool:
        out=list(pool.map(fetch,[ids[j:j+12] for j in range(0,len(ids),12)]))
    pd.DataFrame([x[0] for x in out]).to_csv(ROOT/'batches.csv',index=False)
    d=pd.concat([x[1] for x in out]).sort_values(['source_id','transit_id'])
    assert not d.duplicated(['source_id','transit_id']).any()
    d.to_csv(ROOT/'epochs.csv.gz',index=False,compression={'method':'gzip','mtime':0},float_format='%.16g')


if __name__ == '__main__':
    t = pd.concat([choose(),choose("static")])
    collect(t)
