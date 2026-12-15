"""Audit the main count and its null from the compact tables, without live queries."""
from pathlib import Path
from math import comb
import json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent

def conditional(groups):
    law=np.array([1.])
    for g in groups:
        n=len(g)
        k=int((g.time_kyr<0).sum())
        r=int((g.red_a*g.red_b).sum())
        if r:
            p=[comb(k,j)*comb(n-k,r-j)/comb(n,r) for j in range(r+1)]
            law=np.convolve(law,p)
    assert np.isclose(law.sum(),1.)
    return law

def audit():
    d=pd.read_csv(ROOT/'pairs.csv')
    check=pd.read_csv(ROOT/'checks.csv').iloc[0]
    doubles=pd.read_csv(ROOT/'doubles.csv')
    summary=json.loads((ROOT/'summary.json').read_text())
    ids=d[['gaia4_a','gaia4_b']].to_numpy()
    assert ids.dtype.kind=='i' and len(np.unique(ids))==ids.size
    assert d.time_kyr.abs().between(15,150).all() and d.impact_pc.between(.35,1.5).all()
    assert d.speed_kms.between(15,120).all() and (d.reliability>=.9).all()
    assert (d.red_a==(d.margin_a>0)).all() and (d.red_b==(d.margin_b>0)).all()
    past=d.time_kyr<0
    hit=d.red_a*d.red_b>0
    assert len(d)==check.past_n+check.future_n
    assert hit.sum()==len(doubles)
    assert set(zip(doubles.source_id_a,doubles.source_id_b))==set(map(tuple,ids[hit]))
    assert past.sum()==check.past_n and (~past).sum()==check.future_n
    assert d.loc[past,['red_a','red_b']].to_numpy().sum()==summary['n_past_red_stars']
    assert d.loc[~past,['red_a','red_b']].to_numpy().sum()==summary['n_future_red_stars']
    assert (past&hit).sum()==check.past_hits and ((~past)&hit).sum()==check.future_hits
    groups=[b for _,b in d.groupby('block')]
    assert len(groups)==summary['blocks'] and max(map(len,groups))<=96
    law=conditional(groups)
    p=law[int(check.past_hits):].sum()
    assert np.isclose(p,check.p_upper,rtol=1.e-6,atol=1.e-12)
    assert np.isclose(law@np.arange(len(law)),check.expected_post)
    print(f'{len(d)} disjoint pairs, {int(check.past_hits)} past and {int(check.future_hits)} future double tails, upper p = {p:.7g}')
    print('Independent combinatorial reconstruction passed.')

if __name__=='__main__':
    audit()
