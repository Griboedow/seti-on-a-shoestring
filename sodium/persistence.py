"""Repeat the fixed 4.8 micron contrast on two disjoint sets of images."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'edge'))
import compare

RELEASES=('dr1','qr3')
FACTORS=(0.,1.,1.5,2.)

def read(name):
    return pd.read_csv(ROOT/name,dtype={'id':str})

def measure(q,base,rise):
    a=compare.sp.within(q[q.accepted],6)
    red=a.wave>4.8
    b,r=int((~red).sum()),int(red.sum())
    item=dict(available=len(q),accepted=int(q.accepted.sum()),nmid=b,nred=r,
              eligible=min(b,r)>=3 and b+r>=7)
    if b and r:
        observed=compare.red_edge.stats(a,base)['contrast']
        item.update(contrast=observed,drift_days=a.mjd[red].median()-a.mjd[~red].median())
        for j,factor in enumerate(FACTORS):
            injected=a.copy()
            injected.loc[red,'mJy']*=1.+factor*rise
            z=compare.red_edge.stats(injected,base)['contrast']
            np.testing.assert_allclose(z,(1+observed)*(1+factor*rise)-1,atol=1.e-12)
            item[f'pass_{j}']=bool(item['eligible'] and z>=rise)
    return item

def run():
    base,original,target=compare.original()
    thresholds={k:original[k]['contrast'] for k in RELEASES}
    for release,height in thresholds.items():
        check=measure(target[target.release==release],base,height)
        assert check['eligible'] and check['pass_0']
    plan=read('selection.csv')
    chosen=read('targets.csv')
    q=read('photometry.csv')
    assert set(chosen.id)==set(plan.id) and chosen.id.is_unique and len(chosen)==32
    assert q.key.is_unique and plan.key.is_unique and (q.det==6).all()
    assert not plan.duplicated(['id','obs_id']).any()
    assert not set(chosen.id)&set(compare.sp.data().id)
    assert set(q.release)==set(RELEASES)
    keys=['key','id','obs_id','release']
    assert len(plan.merge(q[keys],on=keys,validate='one_to_one'))==len(q)
    records=[]
    for t in chosen.itertuples():
        row=dict(id=t.id,name=t.name,distance=t.distance)
        passes=[]
        for rel,height in thresholds.items():
            group=q[(q.id==t.id)&(q.release==rel)]
            info=measure(group,base,height)
            passes.append([info.pop(f'pass_{j}',False) for j in range(len(FACTORS))])
            row.update({rel+'_'+k:v for k,v in info.items()})
        row['both']=all(row[rel+'_eligible'] for rel in RELEASES)
        if row['both']:
            row['minimum']=min(row[rel+'_contrast'] for rel in RELEASES)
            row['change']=row['qr3_contrast']-row['dr1_contrast']
            row['min_match']=row['minimum']>=min(thresholds.values())
        row['match'],row['injected'],row['x1_5'],row['x2']=np.all(passes,axis=0)
        records.append(row)
    result=pd.DataFrame(records)
    result.to_csv(ROOT/'comparison.csv',index=False,float_format='%.13g',lineterminator='\n')
    good=result[result.both]
    assert len(good)>0
    print(len(q),'of',len(plan),'frames,',int(q.accepted.sum()),'accepted')
    print(result[['dr1_eligible','qr3_eligible','both','match','min_match','injected','x1_5','x2']].sum())
    d=100*good.change
    print('QR3 minus DR1, percentage points. Median, scaled MAD, RMS',
          d.median(),1.4826*(d-d.median()).abs().median(),np.sqrt(np.mean(d**2)))
    cols=['name','dr1_contrast','qr3_contrast','minimum']
    print('Nearest eligible',good.iloc[0][cols].to_dict())
    print(good.nlargest(5,'minimum')[cols].to_string(index=False))

if __name__=='__main__':run()
