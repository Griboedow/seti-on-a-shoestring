"""Identify the unused stars in the first SPHEREx comparison pool."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent

def stars():
    old=pd.read_csv(ROOT.parent/'colour'/'targets.csv',dtype={'id':str})
    d=pd.read_csv(ROOT.parent/'shortwave'/'hosts'/'scores.csv',dtype={'id':str}).copy()
    d['jk']=d.Jmag-d.Ksmag
    d['mk']=d.MG-d.GK
    d['latitude']=d.beta.abs()
    t=d[d.id==old.id.iat[0]].iloc[0]
    d['d2']=sum(((d[k]-t[k])/s)**2 for k,s in [('bp_rp',.15),('jk',.07),('mk',.45),('Ksmag',.60),('latitude',35)])
    g=d[d.primary&(d.Ksmag>7.5)&(d.mu<1.6)].sort_values('d2')
    assert list(g.id.iloc[:20])==list(old.id.iloc[1:]) and len(g)==105
    q=g.iloc[20:].copy()
    q['ra25']=q.RA_ICRS+9.85*q.pmRA/(3.6e6*np.cos(np.deg2rad(q.DE_ICRS)))
    q['dec25']=q.DE_ICRS+9.85*q.pmDE/3.6e6
    q=q[old.columns].reset_index(drop=True)
    assert q.id.is_unique and not q.id.isin(old.id).any()
    return q

if __name__=='__main__':stars().to_csv(ROOT/'targets.csv',index=False,lineterminator='\n')
