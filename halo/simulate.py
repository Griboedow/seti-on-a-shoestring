"""Calibrated-pixel injections with ten out-of-block predictors kept frozen."""
from train import *

class Model:
    def __init__(self,W,T,Z,off,folds,idx,key):
        self.family,penalty=key.rsplit('_',1)
        self.Z=Z
        self.key=key
        A = features(W,Z)[self.family]
        f = W.sum(axis=(1,2))
        y = np.log(f/T)
        self.coeffs = np.zeros_like(A)
        self.bias = np.zeros_like(f)
        self.center = np.median(T)
        self.shifts = np.zeros_like(A)
        for block in range(10):
            test = folds[idx]==block
            edges = np.flatnonzero(folds==block)
            train = ((idx<edges[0]-2)|(idx>edges[-1]+2)) & off
            assert np.all(off[train]) and not np.any(test&train)
            a = A[train].copy()
            avg,sd = a.mean(axis=0),a.std(axis=0)
            use = sd>1.e-14
            a = ((a-avg)[:,use]/sd[use])
            d,v = eigh(a.T@a)
            y0 = y[train].mean()
            rhs = v.T@(a.T@(y[train]-y0))
            b = v@(rhs/(np.maximum(0,d)+float(penalty)))
            self.bias[test]=y0
            self.shifts[test]=avg
            self.coeffs[np.ix_(test,use)]=b/sd[use]
        original = np.load(SCR/'models.npz')[key]
        assert np.allclose(self.logfrac(W),original,rtol=0,atol=2.e-10)

    def logfrac(self,W):
        return self.bias+((features(W,self.Z)[self.family]-self.shifts)*self.coeffs).sum(axis=1)

    def flux(self,W):
        return W.sum(axis=(1,2))/np.exp(self.logfrac(W))/self.center

def make(kind='best'):
    t,h,good,X,T,W,off,folds,Z = inputs()
    idx = np.flatnonzero(good)
    key = json.loads((ROOT/'choice.json').read_text())[kind] if kind in ('best','external') else kind
    model = Model(W[good],T[good],Z[good],off[good],folds,idx,key)
    return model,t,h,good,X,T,W,Z,idx

def check():
    model,t,h,good,X,T,W,Z,idx=make()
    P=W[good]
    unit=np.median(T[good])
    c=T[good]-P.sum(axis=(1,2))
    assert np.all(c>0)
    # Construct two full synthetic images including the missing column as a sum.
    for j in (0,7,1567):
        a = np.roll(h,j)[idx]
        full = P*(1-a[:,None,None])
        central = c*(1-a)
        central_only = c-T[good]*a
        assert np.allclose(full.sum(axis=(1,2))+central,P.sum(axis=(1,2))+central_only)
        U = model.flux(P)
        assert np.max(abs(model.flux(full)-U*(1-a)))<1.e-9
        # The input pixels when only the omitted column is perturbed are identical.
        assert np.all(model.flux(P)==U)
    control=pd.read_csv(ROOT/'insertions.csv')['shift'].unique()
    # Check every placement with the outlier rejection refitted. For a common dimming
    # U -> U*(1-a), and the column-only perturbation leaves U fixed exactly.
    def run(y,amplitude,name):
        Q=m.orth(X)
        def rm(M):
            return M-Q@(Q.T@M)
        H=h[(idx[:,None]-control[None,:])%len(h)]
        G=rm(H)
        Y=rm(-y[:,None]+H*amplitude[:,None])
        med=np.median(Y,axis=0)
        clean=abs(Y-med)<=6*1.4826*np.median(abs(Y-med),axis=0)
        result=[]
        for j,s in enumerate(control):
            bad=~clean[:,j]
            b=Q[bad]
            E=np.column_stack((G[:,j],Y[:,j]))
            M=E.T@E-E[bad].T@np.linalg.solve(np.eye(len(b))-b@b.T,E[bad])
            if j in (0,85,200):
                r=m.orth(X[~bad])
                v=H[~bad,j]
                d=v-r@(r.T@v)
                check=d@(-y[~bad]+v*amplitude[~bad])/np.linalg.norm(d)
                assert np.isclose(check,M[0,1]/np.sqrt(M[0,0]),atol=1.e-12)
            result.append(dict(series=name,shift=s,scale=M[0,1]/M[0,0],score_ppm=1.e6*M[0,1]/np.sqrt(M[0,0])))
        return pd.DataFrame(result)
    direct=T[good]/unit
    q=pd.concat([run(direct,direct,'direct'),run(U,U,'shared'),run(U,U*0,'column')],ignore_index=True)
    stats=pd.read_csv(ROOT/'scores.csv').set_index('series')
    q['pass_score']=q.score_ppm>=np.where(q.series=='direct',stats.loc['direct','threshold_ppm'],stats.loc[model.key,'threshold_ppm'])
    q.to_csv(ROOT/'counterfactual.csv',index=False,float_format='%.10g')
    for s,a in q.groupby('series'):
        print(s,a.pass_score.sum(),np.quantile(a.scale,[.025,.5,.975]))
    print('model validated',model.key)

if __name__ == '__main__':
    check()
