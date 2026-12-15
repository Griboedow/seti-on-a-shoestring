"""Use only optical astrometry and near-IR photometry to select MIPS controls."""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
DATA.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'twins'))
from fetch import load

LHS=1005873614080407296

def hosts():
    g=load('stars')
    b=load('systems')
    b=b[b.Sep<30]
    g['id']=g.GaiaEDR3
    g['color']=g.BPmag-g.RPmag
    g['MG']=g.Gmag+5*np.log10(g.Plx)-10
    # A broad band around the M-dwarf sequence retains mild outliers.
    q=g[(g.Plx>=25)&(g.Plx/g.e_Plx>=30)&(g.GCNSprob>.90)&(g.RUWE<1.4)&
        (g.IPDfmp<=2)&(g.WDprob<.4)&(g.RFBP>20)&(g.RFRP>20)&
        ~g.id.isin(pd.concat([b.SourceID1,b.SourceID2]))&
        g.color.between(2.55,3.20)&g.Ksmag.between(6.5,9.8)&g.e_Ksmag.between(.001,.05)].copy()
    q['latitude']=SkyCoord(q.RA_ICRS,q.DE_ICRS,unit='deg').galactic.b.deg
    q=q[q.latitude.abs()>=15].copy()
    med=np.array([q.loc[abs(q.color-t)<.055,'MG'].median() for t in q.color])
    q=q[(q.MG-med).between(-.5,1.3)].copy()
    q['ra08']=q.RA_ICRS-8*q.pmRA/3.6e6/np.cos(np.deg2rad(q.DE_ICRS))
    q['dec08']=q.DE_ICRS-8*q.pmDE/3.6e6
    q['seq']=np.arange(len(q))
    return q['id seq color MG Ksmag e_Ksmag ra08 dec08 Plx'.split()].copy()

def query(d):
    p=DATA/'references.csv'
    if not p.exists():
        q=('SELECT t.seq,w.objid,w.ra,w.dec,w.m1_f_psf,w.m1_df_psf,w.m1_f_ap,w.m1_df_ap,'
           'w.m1_snr,w.m1_fluxflag,w.m1_extfrac,w.m1_brtfrac,w.crowded,w.badbkgmatch '
           'FROM slphotdr4 w, TAP_UPLOAD.src t WHERE '
           'CONTAINS(POINT(w.ra,w.dec),CIRCLE(t.ra08,t.dec08,0.0015))=1')
        f=d[['seq','ra08','dec08']].to_csv(index=False).encode()
        r=requests.post('https://irsa.ipac.caltech.edu/TAP/sync',
            data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,UPLOAD='src,param:table'),
            files={'table':('coords.csv',f,'text/csv')},timeout=(12,240))
        r.raise_for_status()
        assert r.content.startswith(b'seq,')
        p.write_bytes(r.content)
    m=d.merge(pd.read_csv(p),on='seq')
    m['offset']=np.hypot((m.ra-m.ra08)*np.cos(np.deg2rad(m.dec)),m.dec-m.dec08)*3600
    m['good']=(m.offset<3)&(m.m1_fluxflag==0)&(m.m1_snr>=20)&(m.m1_brtfrac==0)&(m.m1_extfrac==0)&(
        m.crowded==0)&(m.badbkgmatch==0)&(m.m1_f_psf>0)&(m.m1_f_ap>0)
    m=m.sort_values(['id','good','m1_snr'],ascending=[True,False,False])
    m['used']=m.good&~m.id.duplicated()
    return m

def run():
    d=hosts()
    print('Candidates',len(d),flush=True)
    m=query(d)
    s=m[(m.id==LHS)&m.used].iloc[0]
    for k in ['psf','ap']:
        m[k+'_scaled']=m['m1_f_'+k]/1000*10**(.4*(m.Ksmag-s.Ksmag))
    m.to_csv(ROOT/'control_stars.csv',index=False,float_format='%.10g')
    c=m[m.used&(m.id!=LHS)]
    out=dict(eligible=len(d),matched=int(m.id.nunique()),controls=len(c))
    for r in [.1,.2,.35]:
        sel=c[abs(c.color-s.color)<=r]
        for k in ['psf','ap']:
            y=sel[k+'_scaled']
            value=s['m1_f_'+k]/1000
            out[f'{k}_{r}']=dict(n=len(y),star=value,median=y.median(),mad_scale=1.4826*abs(y-y.median()).median(),
                                 max=y.max(),fraction_above_median=value/y.median()-1)
    (ROOT/'control_summary.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    run()
