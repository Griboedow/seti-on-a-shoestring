"""Retrieve only the AllWISE rows for the cleaned Gaia sample after pair selection."""
import numpy as np
import pandas as pd
from sectors import cache
from astrometry import SCR

QUERY="""SELECT n.source_id,n.dr3_source_id,x.allwise_oid,x.angular_distance,
 x.number_of_neighbours,x.number_of_mates,
 w.designation,w.w2mpro,w.w2mpro_error,w.w3mpro,w.w3mpro_error,w.ph_qual,w.cc_flags,w.ext_flag
 FROM gaiadr4.dr3_neighbourhood AS n
 JOIN gaiadr3.allwise_best_neighbour AS x ON x.source_id=n.dr3_source_id
 JOIN gaiadr1.allwise_original_valid AS w ON w.allwise_oid=x.allwise_oid
 WHERE n.probable_match='true' AND n.source_id IN ({})"""

def fetch_batch(ids,tag):
    query=QUERY.format(','.join(map(str,ids)))
    split=SCR/(tag+'.split')
    if not split.exists():
        df=cache(query,tag)
        if df is not None:
            assert df.source_id.isin(ids).all()
            return df
    if len(ids)<100: raise RuntimeError(f'TAP timeout in small batch {tag}')
    split.touch()
    a,b=np.array_split(ids,2)
    return pd.concat([fetch_batch(a,tag+'a'),fetch_batch(b,tag+'b')],ignore_index=True)

def get_wise():
    stars=pd.read_parquet(SCR/'stars.parquet',columns=['source_id'])
    p=pd.read_parquet(SCR/'chosen.parquet')
    assert len(np.unique(p[['i','j']]))==2*len(p)
    ids=stars.source_id.to_numpy()
    sides=np.array_split(ids,int(np.ceil(len(ids)/2250)))
    parts=[fetch_batch(g,f'wise{k:03d}') for k,g in enumerate(sides)]
    w=pd.concat(parts,ignore_index=True)
    mask=np.ones(len(w),dtype=bool)
    for k in ('source_id','dr3_source_id','allwise_oid'):
        mask &= ~w[k].duplicated(keep=False).to_numpy()
    print('AllWISE rows, unique, multiple',len(w),mask.sum(),(~mask).sum())
    w=w.loc[mask].copy()
    keep=(w.number_of_neighbours==1)&(w.number_of_mates==0)&(w.ext_flag==0)
    keep&=(w.cc_flags.str[1:3]=='00')&(w.ph_qual.str[1]=='A')&w.ph_qual.str[2].isin(['A','B'])
    keep&=(w.w2mpro>7)&w.w3mpro.notna()
    w['colour']=(w.w2mpro-w.w3mpro).where(keep)
    w=stars.merge(w,on='source_id',how='left',validate='one_to_one',sort=False)
    assert w.source_id.equals(stars.source_id)
    print('Gaia rows, clean, valid pairs',len(w),w.colour.notna().sum(),
          np.isfinite(w.colour.to_numpy()[p[['i','j']]]).all(axis=1).sum())
    w.to_parquet(SCR/'wise.parquet',index=False)
    return w

if __name__=='__main__':
    get_wise()
