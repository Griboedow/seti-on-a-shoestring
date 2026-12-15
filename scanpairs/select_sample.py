"""Find nearby pairs with similar geometry and magnitudes using published averages."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'twins'))
import fetch

def candidates():
    a=fetch.load('stars').set_index('GaiaEDR3')
    b=fetch.load('systems')
    b=b[b.Sep.between(2.4,4.5)].copy()
    a=a[['RA_ICRS','DE_ICRS','Gmag','pmRA','pmDE']]
    w=b.join(a.add_suffix('1'),on='SourceID1').join(a.add_suffix('2'),on='SourceID2')
    q=w[w.Gmag1>w.Gmag2].index
    for name in ['SourceID']+list(a.columns):
        w.loc[q,[name+'1',name+'2']]=w.loc[q,[name+'2',name+'1']].to_numpy()
    w=w[w.Gmag1.between(8.7,10.6)&w.Gmag2.between(12.05,12.99)&
        (w.Gmag2-w.Gmag1).between(2.2,4.2)].copy()
    w['distance']=((w.Gmag1-9.582)/.9)**2+((w.Gmag2-12.706)/.5)**2+((w.Sep-3.305)/.9)**2
    w=w.sort_values(['distance','SourceID2'])
    keep=[]
    used=set()
    for r in w.itertuples():
        if r.SourceID1 not in used and r.SourceID2 not in used:
            used.update([r.SourceID1,r.SourceID2])
            keep.append(r.Index)
    return w.loc[keep].reset_index(drop=True)

if __name__=='__main__':
    a=candidates()
    print(len(a),a[['Sep','Gmag1','Gmag2','distance']].iloc[:40].describe().round(3))
    print(a[['SourceID1','SourceID2']].head())
    a.to_csv(SCR/'pool.csv',index=False,float_format='%.14g')
