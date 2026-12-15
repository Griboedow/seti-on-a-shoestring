"""Apply the optical cuts to the full DR4 eclipse catalogue before IR retrieval."""
from pathlib import Path
import numpy as np,pandas as pd,requests,io,time,json,hashlib,sys
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
SESSION=requests.Session()
SESSION.headers.update({'User-Agent':'eclipse-colours / SETI on a Shoestring'})
COLS=['source_id','reference_time','frequency','frequency_error','global_ranking','g_median','g_num_obs']
MAP={'derived_'+k+'_ecl_'+p:k[0]+'_'+p for k in ['primary','secondary']
     for p in ['phase','duration','depth','phase_error']}

def save(d,k):
    d.to_csv(ROOT/k,index=False,float_format='%.14g',lineterminator='\n')

def choose():
    import pyarrow.parquet as pq
    sys.path.insert(0,str(ROOT.parent/'restclocks'))
    from archive import files
    tot=np.zeros(4,dtype=int)
    keep=[]
    for _,path,md5 in files('light'):
        assert hashlib.md5(path.read_bytes()).hexdigest()==md5,path
        a=pq.ParquetFile(path).read(columns=COLS+list(MAP),use_threads=False).to_pandas().rename(columns=MAP)
        tot[0]+=len(a)
        a=a[a.g_median.between(10,14)&(a.g_num_obs>=40)&(a.global_ranking>=.5)]
        tot[1]+=len(a)
        a=a[a.frequency.between(.2,5.)&(a.p_depth>=.08)&a.p_duration.between(.07,.25)]
        tot[2]+=len(a)
        err=np.hypot(a.p_phase_error,2800.*a.frequency_error)
        a=a[(a.frequency_error>0)&(err<=.18*a.p_duration)&a.p_phase.notna()&a.reference_time.notna()]
        tot[3]+=len(a)
        keep.append(a)
    d=pd.concat(keep,ignore_index=True)
    assert d.source_id.is_unique and tot[0]==2392500
    d['order']=[hashlib.sha256(str(i).encode('ascii')).hexdigest() for i in d.source_id]
    d=d.sort_values('order').head(12000).drop(columns='order').sort_values('source_id')
    print('All, bright, geometry, precision, capped',*tot,len(d),flush=True)
    stats=dict(zip(['all','bright','geometry','precision'],map(int,tot)))
    stats['capped']=len(d)
    return d,stats

def query(ids,n):
    sql="""SELECT g.source_id,g.ra,g.dec,g.ref_epoch,g.pmra,g.pmdec,g.parallax,g.bp_rp,g.ruwe,g.b,g.ecl_lat
       FROM gaiadr4.gaia_source AS g WHERE g.unreliable_astrometry='false'
       AND g.unreliable_g_photometry='false' AND g.blended=0 AND g.ipd_frac_multi_peak<=1
       AND g.pmra IS NOT NULL AND g.pmdec IS NOT NULL AND g.source_id IN ({})"""
    q=' '.join(sql.format(','.join(map(str,ids))).split())
    key=hashlib.sha256(q.encode()).hexdigest()[:14]
    file=SCR/('coords_'+key+'.csv')
    for attempt in range(5):
        if file.exists():break
        try:
            time.sleep(2+15*attempt)
            r=SESSION.post(TAP,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',
                         MAXREC=50000,QUERY=q),timeout=(20,180))
            if r.status_code==400:raise ValueError(r.text[:350])
            r.raise_for_status()
            assert r.content.startswith(b'source_id,'),r.content[:180]
            file.write_bytes(r.content)
            print(time.strftime('%H:%M:%S',time.gmtime()),n,len(ids),len(r.content),flush=True)
        except requests.RequestException as e:
            print(n,attempt,type(e).__name__,flush=True)
            if attempt==4:raise
    x=pd.read_csv(file,dtype={'source_id':'int64'})
    assert x.source_id.is_unique and x.source_id.isin(ids).all()
    return x,dict(file=file.name,sha256=hashlib.sha256(file.read_bytes()).hexdigest(),rows=len(x))

def run():
    d,count=choose()
    blocks=np.array_split(d.source_id.to_numpy(),int(np.ceil(len(d)/1600)))
    parts,meta=zip(*(query(ids,j) for j,ids in enumerate(blocks)))
    save(pd.DataFrame(meta),'positions.csv')
    a=d.merge(pd.concat(parts),on='source_id',validate='one_to_one')
    count['targets']=len(a)
    (ROOT/'counts.json').write_text(json.dumps(count,indent=2)+'\n')
    save(a,'targets.csv')
    print('Selected',len(a),flush=True)
if __name__=='__main__':run()
