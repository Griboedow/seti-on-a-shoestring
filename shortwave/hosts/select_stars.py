"""Use a nearby stellar sample defined independently of the WISE colours."""
from pathlib import Path
import sys
import json
import pandas as pd
import numpy as np
from astropy.coordinates import SkyCoord

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
DATA.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parents[1]/'twins'))
from fetch import load

def stars():
    g=load('stars')
    p=load('systems')
    g['id']=g.GaiaEDR3
    c=SkyCoord(g.RA_ICRS,g.DE_ICRS,unit='deg')
    g['lat']=c.galactic.b.deg
    g['beta']=c.barycentrictrueecliptic.lat.deg
    g['mu']=np.hypot(g.pmRA,g.pmDE)/1000
    g['bp_rp']=g.BPmag-g.RPmag
    g['MG']=g.Gmag+5*np.log10(g.Plx)-10
    g['GK']=g.Gmag-g.Ksmag
    g['vt']=4740.47*g.mu/g.Plx
    g['dist']=1000/g.Plx
    g['ra10']=g.RA_ICRS-5.5*g.pmRA/3.6e6/np.cos(np.radians(g.DE_ICRS))
    g['dec10']=g.DE_ICRS-5.5*g.pmDE/3.6e6
    g['near']=g.Plx>=50
    close=p[p.Sep<30]
    cuts={'within_20pc':g.near,'parallax':g.Plx/g.e_Plx>=30,
          'motion':g.mu>=.10,'quality':(g.RUWE<1.4)&(g.IPDfmp<=2)&(g.GCNSprob>.90),
          'isolated':~g.id.isin(pd.concat([close.SourceID1,close.SourceID2])),
          'latitude':g.lat.abs()>=15,
          'dwarf_colours':(g.WDprob<.4)&g.bp_rp.between(.45,3.8)&(g.RFBP>20)&(g.RFRP>20),
          'K_photosphere':g.Ksmag.between(4.,8.5)&g.e_Ksmag.between(.001,.06)}
    mask=np.ones(len(g),bool)
    ref=(g.Plx>=10)
    flow={}
    for k,v in cuts.items():
        mask=mask&v
        if k not in ['within_20pc','motion']:
            ref=ref&v
        flow[k]=int(mask.sum())
    d=g.loc[ref].copy()
    locus=np.arange(.45,3.81,.025)
    med=np.array([d.loc[(d.bp_rp-t).abs()<.075,'MG'].median() for t in locus])
    d['dG']=d.MG-np.interp(d.bp_rp,locus,med)
    d=d[d.dG.between(-.50,1.3)]
    near=d[d.near&(d.mu>=.1)].copy()
    flow['luminosity']=len(near)
    return near.reset_index(drop=True),d[~d.near].copy(),flow

def run():
    d,ref,flow=stars()
    print(flow,'reference',len(ref),flush=True)
    d.to_csv(ROOT/'selected.csv',index=False)
    (ROOT/'selection.json').write_text(json.dumps(flow,indent=2)+'\n')
    from remote import collect
    collect(d)

if __name__=='__main__':
    run()
