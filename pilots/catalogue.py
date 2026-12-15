"""Locate NICER visits to Gaia nearby stars without opening photon events."""
from pathlib import Path
import numpy as np,pandas as pd,requests,sys,gzip,json,hashlib
from scipy.spatial import cKDTree
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'twins'))
from fetch import load
CATALOGUE='https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/heasarc_nicermastr.tdat.gz'

def sky(ra,dec):
    a,d=np.deg2rad(ra),np.deg2rad(dec)
    return np.column_stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])

def pointings():
    p=SCR/CATALOGUE.split('/')[-1]
    if not p.exists():
        r=requests.get(CATALOGUE,timeout=140)
        r.raise_for_status()
        p.write_bytes(r.content)
    header,text=gzip.decompress(p.read_bytes()).decode('utf-8',errors='replace').split('<DATA>')
    cols=header.split('line[1] =')[1].splitlines()[0].split()
    d=pd.DataFrame([l.split('|')[:-1] for l in text.split('</DATA>')[0].splitlines() if '|' in l],columns=cols)
    for k in ['target_ra','target_dec','ra','dec','time','end_time','public_date','exposure','num_fpm']:
        d[k]=pd.to_numeric(d[k],errors='coerce')
    selected=d[(d.public_date<61389)&(d.exposure>=250)&(d.num_fpm>=40)&d.target_ra.notna()&
          d.target_dec.notna()&(d.processing_status=='VALIDATED')].copy()
    print('All, usable',len(d),len(selected))
    (ROOT/'source.json').write_text(json.dumps(dict(url=CATALOGUE,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
             rows=len(d),used=len(selected),created=header.split('CREATION DATE:')[1].splitlines()[0].strip()),indent=2))
    return selected

def visit_list():
    d=pointings()
    stars=load('stars')
    cut=stars[(stars.Plx>=10.)&stars.pmRA.notna()&stars.pmDE.notna()&(stars.WDprob<.5)].copy()
    coords=sky(d.target_ra,d.target_dec)
    dist,i=cKDTree(sky(cut.RA_ICRS,cut.DE_ICRS)).query(coords)
    partner=cut.iloc[i].copy()
    d['source']=partner.GaiaEDR3.to_numpy()
    d['target_sep']=np.rad2deg(dist)*3600
    d['pointing_sep']=np.rad2deg(np.linalg.norm(coords-sky(d.ra,d.dec),axis=1))*3600
    d['distance']=1000./partner.Plx.to_numpy()
    d['G']=partner.Gmag.to_numpy()
    d=d[(d.target_sep<30.)&(d.pointing_sep<=100.)].copy()
    print('Selected',len(d),d.source.nunique(),d.exposure.sum())
    cols='source name target_sep pointing_sep distance G obsid time end_time exposure public_date subject_category'.split()
    d=d[cols].sort_values(['source','time','obsid']).reset_index(drop=True)
    assert d.obsid.is_unique
    d.to_csv(SCR/'all_targets.csv',index=False)
    agg=d.groupby('source').agg(name=('name','first'),n=('obsid','size'),t=('exposure','sum'),
         t0=('time','min'),t1=('time','max'),pc=('distance','mean'),category=('subject_category','first')).reset_index()
    agg['span']=agg.t1-agg.t0
    print(agg.sort_values('t',ascending=False).head(18)[['name','n','t','span','pc']].round(1).to_string(index=False))
    for n in [2,3,4,6,8]:
        valid=agg[(agg.n>=n)&(agg.span>=7)]
        print(n,len(valid),valid.n.sum(),int(valid.t.sum()))
    agg.to_csv(SCR/'summary.csv',index=False)
if __name__=='__main__':visit_list()
