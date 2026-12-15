"""Fit a straight line in flux space with errors on both axes."""
from reduce import ROOT, SCR, pd, np, save, verify, DTYPE

library = pd.read_csv(ROOT/'spectra.csv')
grid = library[(library['T']<=1200) | (library['T']>=3500)]
T, R, H = grid[['T','r32','r42']].to_numpy().T
COOL = T<=1200

def centered(y, e):
    return y-np.average(y, weights=e**-2)

def fit(x,y,ex,ey):
    r = R[:,None]
    v = ey**2 + (r*ex)**2
    z = y-r*x
    z -= ((z/v).sum(1)/(1./v).sum(1))[:,None]
    costs = (z*z/v).sum(1)
    cold = np.argmin(np.where(COOL,costs,np.inf))
    hot = np.argmin(np.where(~COOL,costs,np.inf))
    cx = np.sum((centered(x,ex)/ex)**2)
    cy = np.sum((centered(y,ey)/ey)**2)
    gain = min(cx,cy,costs[hot])-costs[cold]
    def flux(j):
        # Orthogonal projection with two different measurement variances.
        a = x + z[j]*R[j]*ex**2/v[j]
        return H[j]*(a-a.mean())
    info = dict(gain=gain,cool=int(T[cold]),hot=int(T[hot]),cost=costs[cold],
                hot_cost=costs[hot],w2_constant=cx,w3_constant=cy)
    return info,flux(cold),flux(hot)

def load(late=False):
    return pd.read_csv(SCR/('late.csv.gz' if late else 'early.csv.gz'),dtype=DTYPE)

def run():
    x = load()
    rows = []
    pred = np.zeros((len(x),2))
    for sid,d in x.groupby('source_id'):
        info,a,b = fit(*d[['f2','f3','e2','e3']].to_numpy().T)
        rows.append(dict(source_id=sid,n=len(d),**info))
        pred[d.index,0],pred[d.index,1] = a,b
    x[['cool4','hot4']] = pred
    ranked = pd.DataFrame(rows).sort_values(['gain','source_id'],ascending=[False,True])
    top = ranked.head(12)
    ctrl = ranked.iloc[12:].sample(n=512,random_state=20261215).sort_values('source_id')
    print(len(ranked),'eligible',len(x),'scans',int((ranked.gain>0).sum()),'positive')
    print(top.to_string(index=False))
    save(top,'predictions.csv')
    save(ctrl,'controls.csv')
    save(x[x.source_id.isin(set(top.source_id)|set(ctrl.source_id))],'forecasts.csv')
    verify(create=not (ROOT/'lock.json').exists())

if __name__ == '__main__':
    run()
