"""Compare the fixed K predictors to a caller-supplied table of eligible D6 stars."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parent


def compare(eligible):
    """Input columns are Gaia 'id' (string) and 'contrast' (fractional, already filtered).

    Returns the 13 prespecified stars, including missing ones, and a summary dict.
    Does not open image files, inspect an external study or write any results.
    """
    results = eligible[['id','contrast']].copy()
    if pd.api.types.is_float_dtype(results.id):
        raise ValueError('Read the Gaia id column as a string to preserve all digits.')
    results['id'] = results.id.astype(str)
    if not results.id.is_unique or not np.isfinite(results.contrast).all():
        raise ValueError('Supply one finite contrast per eligible star.')
    frozen = pd.read_csv(ROOT/'k_rank.csv',dtype={'id':str})
    frozen = frozen[frozen.co_rank.notna()].sort_values('co_rank')
    full = frozen.merge(results,how='left',on='id',validate='one_to_one')
    t = full[full.contrast.notna()].copy()
    n = len(t)
    groups = [np.where(t.subtype.to_numpy()==s)[0] for s in ['M4V','M5V']]
    high = t.loc[t.co_rank<=3,'contrast']
    low = t.loc[t.co_rank>=11,'contrast']
    out = dict(n=n,M4=len(groups[0]),M5=len(groups[1]),high_n=len(high),low_n=len(low),
               high_minus_low=high.median()-low.median() if min(len(high),len(low))>=2 else np.nan,
               rho=np.nan,p_stratified=np.nan,outcome='insufficient')
    if n<8 or min(map(len,groups))<3 or t.contrast.nunique()<2:
        return full,out
    x,y = (rankdata(t[col])-(n+1.)/2 for col in ['CO','contrast'])
    observed = x@y
    out['rho'] = float(observed/np.sqrt((x@x)*(y@y)))
    # Keep the subtype-specific distribution of D6 fixed under permutation.
    rng = np.random.default_rng(1817)
    ge = 0
    for _ in range(100):
        v = np.tile(y,(1000,1))
        for g in groups:
            v[:,g] = rng.permuted(v[:,g],axis=1)
        ge += int(np.sum(v@x>=observed-1.e-10))
    out['p_stratified'] = (1+ge)/100001
    out['outcome'] = ('positive association' if out['rho']>0 and out['p_stratified']<=.05
                      else 'no clear positive association')
    return full,out
