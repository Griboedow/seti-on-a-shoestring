"""Independent spectral classifications and field strengths for a Gaia XP power check."""
from pathlib import Path
import numpy as np,pandas as pd,requests,io,time,json,hashlib
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
DL='https://gea.esac.esa.int/data-server/data'
TARGET=1005873614080407296
codes={'499':'499/1890','518':'518/3055','527':'527/8687'}

def cfa(code,i):
    p=SCR/f'{code}_cfa.tsv'
    if not p.exists():
        r=requests.get(VIZ,params={'-source':'J/MNRAS/'+codes[code],'-out.all':'1','-out.max':'4000'},timeout=90)
        r.raise_for_status()
        p.write_bytes(r.content)
    lines=p.read_text(encoding='utf-8',errors='replace').split('#Table')[i].splitlines()
    k=next(i for i,s in enumerate(lines) if s.startswith('recno'))
    return pd.read_csv(io.StringIO('\n'.join([lines[k]]+lines[k+3:])),sep='\t',dtype=str,comment='#').apply(lambda a:a.str.strip())

def choose():
    b=pd.concat([cfa('499',1).rename(columns={'WDJ':'Name'}),cfa('518',2)])[['Name','<B>']]
    a=cfa('527',1)
    v=a.merge(b,how='left')
    for k in ['Teff','GMAG','BP-RP','logg','Plx','<B>']:v[k]=pd.to_numeric(v[k],errors='coerce')
    v=v[v.Teff.between(5000,8500)].copy()
    v['B']=v['<B>']
    v['source']=v.GaiaDR3.astype('int64')
    v['mag']=v.GMAG+5*np.log10(100./v.Plx)
    mag=v[v.SpType.str.startswith('DA')&v.B.between(1.,25.)].copy()
    ctl=v[(v.SpType=='DA')&v.B.isna()&(v.mag<17.)].copy()
    mag['class']='DAH'
    ctl['class']='DA'
    nearest=[]
    for r in mag.itertuples():
        cost=((ctl.Teff-r.Teff)/250)**2+((ctl.logg-r.logg)/.2)**2+((ctl.mag-r.mag)/1.3)**2
        nearest.extend(cost.nsmallest(6).index)
    stars=pd.concat([mag,ctl.loc[sorted(set(nearest))]]).copy()
    cols=['source','class','Name','SpType','Teff','logg','B','mag','BP-RP']
    stars=stars[cols].reset_index(drop=True)
    red=pd.read_csv(ROOT.parent/'photocentre/comparison_stars.csv')
    # Match the colour and luminosity of the cool star. Reserve ordinary
    # scatter in its blue light for the mock composite validation.
    red['cost']=((red.absolute_Ks-7.12)/.16)**2+((red.RPK-2.885)/.05)**2
    red=red[(abs(red.BP_RP_residual)<.11)].nsmallest(80,'cost').copy()
    red['class']='M'
    red['BP-RP']=red.BP_RP
    d=pd.concat([stars,red[['source','class','BP-RP','absolute_Ks','RPK']],pd.DataFrame([dict(source=TARGET)])],ignore_index=True)
    d.loc[d.source==TARGET,'class']='target'
    assert d.source.is_unique and d.source.dtype.kind=='i'
    return d

def query(d):
    rows=[]
    for i in range(0,len(d),60):
        ids=','.join(str(k) for k in d.iloc[i:i+60].source)
        q="SELECT source_id,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,has_xp_sampled,has_xp_continuous FROM gaiadr3.gaia_source WHERE source_id IN ("+ids+")"
        key=hashlib.sha256(q.encode()).hexdigest()[:10]
        p=SCR/f'table_{key}.csv'
        if not p.exists():
            r=requests.get(TAP,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=(20,180))
            r.raise_for_status()
            assert r.content.startswith(b'source_id,')
            p.write_bytes(r.content)
            time.sleep(.5)
        rows.append(pd.read_csv(p))
    x=d.merge(pd.concat(rows).rename(columns={'source_id':'source'}),how='left',validate='one_to_one')
    x.to_csv(ROOT/'standards.csv',index=False)
    print(x.groupby('class')[['has_xp_sampled','has_xp_continuous']].agg(['size','sum']).to_string())
    print(x[x['class']=='DAH'][['Name','Teff','B','mag','has_xp_sampled']].round(2).to_string(index=False))
if __name__=='__main__':query(choose())
