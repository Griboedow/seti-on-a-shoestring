"""Reconstruct the target halves from original scans and check target ranks."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
clock, = pd.read_csv(PROJECT/'epoch/fits.csv').query(
    "mode=='joint' and band=='rv' and not elliptic").itertuples()
data = pd.read_csv(PROJECT/'floor/target.csv').sort_values('mjd')
data['visit'] = (data.mjd.diff()>10).cumsum()
data['angle'] = ((data.phase-clock.combined_W2)%1)*(2*np.pi)
later = pd.read_csv(HERE/'target_split.csv').set_index('visit')
selected = []
for v, scans in data.query('visit>=2').groupby('visit'):
    g = scans.sort_values('angle')
    if len(g)<12:
        continue
    halves = []
    for side in [0,1]:
        subset = g.iloc[side::2]
        t = subset.angle.to_numpy()
        d = np.array([np.ones(len(t)),np.cos(t),np.sin(t),np.cos(2*t),np.sin(2*t)])
        gram = (d*subset.w.to_numpy())@d.T
        if np.linalg.cond(gram)>100:
            break
        halves.extend(np.linalg.solve(gram,d@(subset.y*subset.w).to_numpy())[:3])
    if len(halves)==6:
        selected.append(v)
        np.testing.assert_allclose(later.loc[v,['MA','CA','SA','MB','CB','SB']],halves,atol=1e-8)
assert selected==list(later.index)


def score(d, col):
    vals = d[['MA','MB',col+'A',col+'B']]
    centered = vals-vals.groupby(d.index%2).transform('mean')
    ab = centered.MA.corr(centered[col+'B'])
    ba = centered.MB.corr(centered[col+'A'])
    return (ab+ba)/2


for name in ['raw','corrected']:
    d = later if name=='raw' else later.div(later.scale,axis=0)
    z = pd.read_csv(HERE/('split_'+name+'.csv')).set_index('star')
    for col in ('C','S'):
        c = score(d,col)
        worst = min(score(d.drop(v),col) for v in d.index)
        average,low,count = [z.loc[0,col+'_'+k] for k in ('average','min_delete','average_below')]
        np.testing.assert_allclose([average,low],[c,worst],rtol=0,atol=1e-8)
        assert count==sum(z.drop(0)[col+'_average'] < c)
        print(name,col,len(later),c,worst,count,len(z)-1)
