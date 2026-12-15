"""Acquire only oscillations, spectroscopy, Ks and Gaia data for selection."""
from pathlib import Path
import numpy as np
import pandas as pd
import requests,sys,time,json,io,hashlib
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
SESSION=requests.Session()
SESSION.headers.update({'User-Agent':'seismic-giants / SETI on a Shoestring'})
PIPES=['COR','ELS','GAU','SYD','A2Z','DIA','CAN']
SEIS='KIC EvolSt CatTab NNumax NDNu Quar Numax e_Numax DNu e_DNu Radius e_Radius loggSeis Teff e_Teff [Fe/H] GaiaDR3 2MASS'.split()
BASE='KIC plx e_plx Ksmag e_Ksmag RSH'.split()
FREQ=['KIC']+[name+'-'+p for p in PIPES for name in ['Nmax','DNu']]
GQUERY="""SELECT n.dr3_source_id, g.source_id, g.ra, g.dec, g.parallax, g.parallax_error,
 g.tentative_parallax_bias, g.ruwe, g.ipd_frac_multi_peak, g.bp_rp, g.phot_g_mean_mag,
 g.phot_bp_mean_flux_over_error, g.phot_rp_mean_flux_over_error, g.b
 FROM gaiadr4.dr3_neighbourhood AS n JOIN gaiadr4.gaia_source AS g ON n.source_id=g.source_id
 WHERE n.probable_match='true' AND g.unreliable_astrometry='false'
 AND g.unreliable_g_photometry='false' AND g.blended=0 AND n.dr3_source_id IN ({})"""
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def download(tag,url,params):
    p=SCR/(tag+'.txt')
    token=hashlib.sha256(json.dumps(params,sort_keys=True).encode()).hexdigest()
    info=p.with_suffix('.json')
    if p.exists() and info.exists():
        job=json.loads(info.read_text())
        assert job['key']==token and job['sha256']==sha(p)
        return p
    for attempt in range(5):
        try:
            time.sleep(2+12*attempt)
            if url==VIZ:r=SESSION.get(url,params=params,timeout=(20,180))
            else:r=SESSION.post(url,data=params,timeout=(20,180))
            if url==TAP and r.status_code in (408,413,414,504):return
            if r.status_code in (400,403,404):raise ValueError(r.text[:350])
            r.raise_for_status()
            if b'<VOTABLE' in r.content[:500] or b'<html' in r.content[:500]:raise ValueError(r.content[:350])
            p.write_bytes(r.content)
            info.write_text(json.dumps(dict(file=p.name,bytes=p.stat().st_size,key=token,sha256=sha(p))))
            print(time.strftime('%H:%M:%S',time.gmtime()),tag,len(r.content),flush=True)
            return p
        except requests.RequestException as e:
            print(tag,attempt,type(e).__name__,flush=True)
            if attempt==4:
                if url==TAP:return
                raise

def viz(table,keys):
    parms={'-source':f'J/ApJS/276/69/table{table}','-out':','.join(keys),'-out.max':'unlimited'}
    path=download(f'table{table}',VIZ,parms)
    rows=path.read_text(encoding='utf-8',errors='replace').splitlines()
    i=next(i for i,s in enumerate(rows) if s.startswith('KIC\t'))
    lines=[rows[i]]+rows[i+3:]
    d=pd.read_csv(io.StringIO('\n'.join(lines)),sep='\t',dtype=str,comment='#')
    assert set(d.columns)==set(keys),(table,set(keys)-set(d.columns))
    assert d.KIC.is_unique
    for k in keys:
        d[k]=d[k].str.strip()
        if k not in ['CatTab','EvolSt','2MASS','GaiaDR3']:
            d[k]=pd.to_numeric(d[k],errors='coerce')
    return d

def seismic():
    first=viz(4,SEIS)
    second=viz(5,BASE)
    third=viz(9,FREQ)
    allrows=first.merge(second,on='KIC',how='left',validate='one_to_one').merge(
        third,on='KIC',how='left',validate='one_to_one')
    print(pd.crosstab(allrows.CatTab,allrows.EvolSt),flush=True)
    mask=allrows.GaiaDR3.str.fullmatch('[0-9]+',na=False)&~allrows.GaiaDR3.duplicated(keep=False)
    return allrows[mask].rename(columns={'[Fe/H]':'feh','2MASS':'identifier','GaiaDR3':'dr3_source_id'}).astype({'dr3_source_id':'int64'})

def tap(ids,template,tag):
    split=SCR/(tag+'.split')
    if not split.exists():
        q=' '.join(template.format(','.join(map(str,ids))).split())
        p=download(tag,TAP,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=50000,QUERY=q))
        if p:
            t=pd.read_csv(p,dtype={'dr3_source_id':'int64','source_id':'int64','ph_qual':str,'cc_flags':str})
            assert len(t)<50000 and t.dr3_source_id.isin(ids).all()
            return t
    if len(ids)<60:raise RuntimeError('TAP could not supply '+tag)
    split.touch()
    return pd.concat([tap(sub,template,tag+letter) for sub,letter in zip(np.array_split(ids,2),'ab')])

def fetch(ids,template,tag):
    ids=np.array(sorted(set(ids)))
    blocks=np.array_split(ids,int(np.ceil(len(ids)/1600)))
    a=pd.concat([tap(g,template,f'{tag}{i:02d}') for i,g in enumerate(blocks)],ignore_index=True)
    return a[~a.dr3_source_id.duplicated(keep=False)&~a.source_id.duplicated(keep=False)].copy()

def manifest(tags,path):
    pd.DataFrame([json.loads(f.read_text()) for f in sorted(SCR.glob('*.json'))
                  if f.stem.startswith(tags)]).to_csv(ROOT/path,index=False)

def early():
    s=seismic()
    print(len(s),'unique Gaia IDs',flush=True)
    if '--metadata' in sys.argv:return
    g=fetch(s.dr3_source_id,GQUERY,'gaia')
    d=s.merge(g,on='dr3_source_id',how='inner',validate='one_to_one')
    d.to_csv(SCR/'observations.csv',index=False)
    manifest(('table','gaia'),'inputs.csv')
    print(len(d),'unambiguous DR4 IDs')

if __name__=='__main__':early()
