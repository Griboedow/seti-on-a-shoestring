"""Freeze a spectroscopic distance for each previously unmeasured star."""
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent

def choose(a):
    earlier=set()
    for study in ['colour','edge','secondary','photosphere']:
        path=ROOT.parent/study/'photometry.csv'
        earlier.update(pd.read_csv(path,dtype={'id':str},usecols=['id']).id)
    assert '1005873614080407296' in earlier
    a=a.copy()
    assert a.loc[a.id.isin(earlier),'prior_spherex'].all()
    a['used_before']=a.prior_spherex
    target=pd.read_csv(ROOT.parent/'absorption/structure_stars.csv').set_index('name').loc['J0605+6049']
    a['distance']=(a.Na_A-target.Na_A)**2+((a.coefficient-target.coefficient)/.1)**2
    a['eligible']=a.match&~a.used_before&(a.ks>=7.5)
    assert len(a)==80
    a[['name','ks','Na_A','coefficient','sep00_as','second00_as','dpm_masyr','dks',
       'duplicate_best','match','used_before','eligible','distance']].to_csv(ROOT/'eligibility.csv',index=False,lineterminator='\n')
    cols='id name Na_A coefficient distance RA_ICRS DE_ICRS pmRA pmDE Plx Ksmag RUWE shared_2mass shared_wise gcns_system ra25 dec25'.split()
    q=a[a.eligible].sort_values(['distance','name'])[cols]
    assert q.id.is_unique and not q.id.isin(earlier).any()
    q.to_csv(ROOT/'ranked.csv',index=False,lineterminator='\n')
    print(len(a),int(a.match.sum()),len(q))
    print(q[['name','Na_A','coefficient','RUWE']].head().to_string(index=False))

if __name__=='__main__':
    from catalogue import run
    choose(run())
