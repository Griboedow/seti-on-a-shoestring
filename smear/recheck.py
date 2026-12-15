"""Refit the six-MAD mask separately after every injected dimming."""
from measure import *
from scipy.linalg import solve

def tests(y,h,idx,X,controls):
    i = np.flatnonzero(idx)
    Q = orth(X)
    def residual(z):
        return z - Q@(Q.T@z)
    g = h[(i[:,None]-controls[None,:])%len(h)]
    G = residual(g)
    a = residual(y)
    output = []
    for k in (0,1,3,10):
        Z = a[:,None]+k*G
        m = np.median(Z,axis=0)
        scale = np.median(abs(Z-m),axis=0)*1.4826
        excluded = abs(Z-m)>6*scale
        for j,c in enumerate(controls):
            # Least squares cross-products after deleting individual outliers.
            # See the direct QR comparison below.
            bad = excluded[:,j]
            B = Q[bad]
            E = np.column_stack((G[:,j],Z[:,j]))
            M = E.T@E - E[bad].T@solve(np.eye(len(B))-B@B.T,E[bad],assume_a='pos')
            score = M[0,1]/np.sqrt(M[0,0])
            if j in (0,128,255):
                x = orth(X[~bad])
                f = g[~bad,j]
                d = f - x@(x.T@f)
                check = d@(y[~bad]+k*f)/np.linalg.norm(d)
                assert np.isclose(check,score,rtol=1.e-6,atol=1.e-12)
            output.append((c,k,bad.sum(),score*1.e6))
    return pd.DataFrame(output,columns=['shift','multiplier','excluded','refit_ppm'])

if __name__ == '__main__':
    a = dict(np.load(SCR/'joined.npz'))
    t,h,idx,X=design(a)
    report = pd.read_csv(ROOT/'results.csv').set_index('series')
    injected = pd.read_csv(ROOT/'inject.csv')
    rows = []
    for series in ('joint','masked','virtual','target','target_raw'):
        key = dict(target='direct',target_raw='direct_raw').get(series,series)
        y = a[key] if key in a else a['masked']+a['virtual']
        z = -y[idx]/report.loc[series,'count_unit']
        part = injected[injected.series==series]
        re = tests(z,h,idx,X,part['shift'].unique())
        tab = part.merge(re,on=['shift','multiplier'],validate='one_to_one')
        tab['refit_hit'] = (tab['refit_ppm']>=report.loc[series,'threshold_ppm']).astype(int)
        assert np.allclose(tab.query('multiplier==0').refit_ppm,tab.query('multiplier==0').score_ppm,atol=1.e-4)
        print(series,tab.groupby('multiplier')['refit_hit'].sum().to_list())
        rows.append(tab)
    pd.concat(rows).to_csv(ROOT/'refit.csv',index=False,float_format='%.10g')
