"""Freeze published spectroscopy, astrometry, and orbital reference rows."""
import io
import json
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import requests

ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'cache'
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
IDS={'rv':('J/AJ/170/343/table5',{'HD':'219134'}),
     'sol':('J/AJ/170/343/table6',{'HD':'219134'}),
     'harpsn':('J/A+A/584/A72/table6',{}),
     'gaia':('I/355/gaiadr3',{'Source':'2009481748875806976',
                  '-out':'Source,RA_ICRS,DE_ICRS,e_RA_ICRS,e_DE_ICRS,Plx,e_Plx,pmRA,e_pmRA,pmDE,e_pmDE,RUWE,RV,e_RV','-out.max':'5'})}


def fetch(key):
    source,opts=IDS[key]
    p=CACHE/(key+'.tsv')
    para={'-source':source}
    if key!='gaia':
        para.update({'-out.max':'unlimited','-out.all':'1'})
    para.update(opts)
    if not p.exists():
        r=requests.get(VIZ,params=para,timeout=60)
        r.raise_for_status()
        assert '#Table' in r.text
        p.write_bytes(r.content)
    text=[l for l in p.read_text(encoding='utf-8').splitlines() if l.strip() and not l.startswith('#')]
    frame=pd.read_csv(io.StringIO('\n'.join(text[:1]+text[3:])),sep='\t',skipinitialspace=True)
    for k in frame.select_dtypes('str'):
        frame[k]=frame[k].str.strip()
    return frame,dict(parameters=para,rows=len(frame),sha256=hashlib.sha256(p.read_bytes()).hexdigest())


def main():
    CACHE.mkdir(exist_ok=True)
    results,log={},{}
    for k in IDS:
        results[k],log[k]=fetch(k)
    gaia=results['gaia']
    assert len(gaia)==1 and int(gaia.Source.iloc[0])==2009481748875806976
    gaia.to_csv(ROOT/'astrometry.csv',index=False)
    results['sol'].to_csv(ROOT/'signals.csv',index=False)
    v=results['rv']
    v=v[v.Inst!='HARPS-North'].copy()
    a=v[['BJD','RVel','e_RVel','Inst','S-ind','BibCode']].copy()
    a.columns=['bjd','rv','error','instrument','activity','ref']
    h=results['harpsn']
    b=pd.DataFrame(dict(bjd=h.BJD+2400000,rv=1000*h.RV,error=1000*h.e_RV,
                        instrument='HARPS-North',activity=h["logR'HK"],ref='2015A&A...584A..72M'))
    combined=pd.concat([a,b],ignore_index=True).sort_values('bjd')
    assert combined.error.min()>0 and combined.bjd.min()>2448000
    combined.to_csv(ROOT/'rv.csv',index=False,float_format='%.14g')
    log['combined_rows']=len(combined)
    (ROOT/'sources.json').write_text(json.dumps(log,indent=2)+'\n')
    print(combined.groupby('instrument').agg({'bjd':['min','max','count'],'rv':['median','std'],'activity':'count'}))


if __name__=='__main__':
    main()
