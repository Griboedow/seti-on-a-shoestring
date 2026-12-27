"""Offline scan-level fit with one joint constraint on each visit's mean."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import lstsq

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
TERMS = ('C','S')
FIELDS = {0:'q0',1:'q1',-1:'opposite',.8:'q08'}


def scans():
    clock, = pd.read_csv(PROJECT/'epoch/fits.csv').query(
        "mode=='joint' and band=='rv' and not elliptic").itertuples()
    x = pd.read_csv(PROJECT/'floor/target.csv').sort_values('mjd')
    x['visit'] = x.mjd.diff().gt(10).cumsum()
    x['theta'] = 2*np.pi*(x.phase-clock.combined_W2)
    target = pd.read_csv(HERE/'target.csv').set_index('visit')
    field = pd.read_csv(HERE/'visits.csv.gz').query('star != 0')
    assert field.star.nunique() == 230
    grid = field.pivot(index='visit',columns='star',values='M')
    for parity in (0,1):
        block = grid.loc[grid.index%2==parity]
        factors = (block/block.median()).median(axis=1)
        np.testing.assert_allclose(factors, target.loc[factors.index,'scale'], atol=1e-11,rtol=0)
    d = x[x.visit>=2].merge(target[['scale']],on='visit',validate='many_to_one')
    assert len(d)==289 and d.visit.nunique()==21
    return d


def residual(a,y):
    # QR with column pivoting. Keep the two terms at twice the frequency free.
    b, _, rank, _ = lstsq(a,y,lapack_driver='gelsy')
    assert rank==a.shape[1]
    return np.sum((y-a@b)**2)


def joint(d,corrected):
    """Report extra weighted RSS per constraint relative to free visit means."""
    visits, index = np.unique(d.visit,return_inverse=True)
    mask = np.eye(len(visits))[index]
    parity = np.unique(visits%2)
    season = np.column_stack([d.visit%2==p for p in parity])
    dof = len(visits)-len(parity)
    scale = d.scale.to_numpy() if corrected else np.ones(len(d))
    theta = d.theta.to_numpy()
    weight = np.sqrt(d.w.to_numpy())
    rhs = weight*d.y.to_numpy()
    # Multiplication by scale undoes dividing calibrated flux and its error
    # by the same visit factor, leaving the whitened right-hand side unchanged.
    w = (weight*scale)[:,None]
    basis = [f(k*theta)[:,None] for k in (1,2) for f in (np.cos,np.sin)]
    free = np.column_stack([mask]+[mask*b for b in basis])
    best = residual(w*free,rhs)
    out = {}
    for j,term in enumerate(TERMS):
        for q,label in FIELDS.items():
            # M_i = A_parity + q X_i. Add q to the column multiplying X_i.
            cols = [mask*(b+q) if i==j else mask*b for i,b in enumerate(basis)]
            restricted = residual(w*np.column_stack([season]+cols),rhs)
            out[term+'_'+label] = (restricted-best)/dof
        prefix = term+'_'
        a,b = out[prefix+'opposite'],out[prefix+'q1']
        out[prefix+'gain'] = out[prefix+'q0']-b
        out[prefix+'D'] = (a-b)/(a+b)
    return out


def verify(d,method):
    adjusted = method=='corrected'
    saved = pd.read_csv(HERE/(method+'.csv')).set_index('star')
    follow = pd.read_csv(HERE/('signed_'+method+'.csv')).set_index('star')
    field = saved.drop(0)
    all_visits = joint(d,adjusted)
    halves = [joint(d[d.visit%2==p],adjusted) for p in (0,1)]
    omissions = pd.DataFrame({v:joint(d[d.visit!=v],adjusted) for v in d.visit.unique()}).T
    for term in TERMS:
        prefix = term+'_'
        gain, signed = prefix+'gain',prefix+'D'
        checks = {prefix+name:all_visits[prefix+name] for name in [*FIELDS.values(),'gain']}
        checks[prefix+'even'] = halves[0][gain]
        checks[prefix+'odd'] = halves[1][gain]
        checks[prefix+'min_delete'] = omissions[gain].min()
        for key,value in checks.items():
            np.testing.assert_allclose(value,saved.at[0,key],rtol=0,atol=2e-8)
        below = (field[gain]<all_visits[gain]).sum()
        assert below==saved.at[0,gain+'_below']
        a,b = field[prefix+'opposite'],field[prefix+'q1']
        peers = (a-b)/(a+b)
        count = (peers<all_visits[signed]).sum()
        # In signed tables the columns named gain hold the symmetric contrast.
        np.testing.assert_allclose(follow.loc[field.index,gain],peers,rtol=0,atol=2e-8)
        expected = [all_visits[signed],halves[0][signed],halves[1][signed],omissions[signed].min()]
        for suffix, value in zip(['gain','even','odd','min_delete'],expected):
            np.testing.assert_allclose(follow.at[0,prefix+suffix],value,rtol=0,atol=2e-8)
        assert count==follow.at[0,gain+'_below']
        print(method,term,'Q(0,1,-1,0.8)',np.round(list(checks.values())[:4],7))
        print(f'  gain above {below}/{len(field)}, worst deletion {omissions[gain].min():.7f}')
        print(f'  D {all_visits[signed]:.7f} above {count}/{len(field)}, '
              f'even {halves[0][signed]:.7f}, odd {halves[1][signed]:.7f}, '
              f'worst deletion {omissions[signed].min():.7f}')


if __name__ == '__main__':
    data = scans()
    for name in ('raw','corrected'):
        verify(data,name)
