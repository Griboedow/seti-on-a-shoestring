"""Fit the moving stellar shadow and ask whether an added continuum transfers."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import qr

ROOT = Path(__file__).resolve().parent
VEL = np.arange(-10,11)
V = [f"v{x:+d}" for x in VEL]
CASES = ['primary','rotation','curvature','time','ingress','egress','faint','raw']
MASKS = ['Fe','Ni+Ti','Ni','Ti']


def table(night,case):
    d = pd.read_csv(ROOT/'exposures.csv').query('night==@night').copy()
    if case=='faint' and night==11:
        d = d.iloc[:-1]
    if case in ['ingress','egress']:
        u = d.minutes*(1 if case=='egress' else -1)
        d = d[~u.between(28.46-2.5,54.46+2.5)]
    return d.reset_index(drop=True)


def profile(d,mask,case='primary'):
    df = pd.read_csv(ROOT/'profiles.csv')
    key = 'raw' if case=='raw' else 'sky'
    g = df[(df['product']==key)&df.element.isin(mask.split('+'))&df.exp.isin(d.exp)].sort_values('exp')
    n = int(g.groupby('exp').n.sum().iloc[0])
    arr = g[V].mul(g.n,axis=0).groupby(g.exp).sum().loc[d.exp].to_numpy()/n
    return n,arr


def design(d,case):
    # At (time i, velocity j), the blocked patch contributes a local profile
    # at j - rotation_i, centered on its own velocity. Move a free profile
    # and its limb derivative, using linear interpolation between knots.
    a = d.depth.to_numpy()
    t = d.minutes.to_numpy()/120
    u = d.velocity.to_numpy()*(3.5/3.05 if case=='rotation' else 1.)
    knots = np.arange(-14,15)
    shift = np.maximum(0,1-abs(VEL[None,:,None]-u[:,None,None]-knots[None,None,:]))
    patch = -a[:,None,None]*shift
    limb = d.mu.to_numpy()-.5
    trend = np.eye(len(VEL))[None,:,:]
    pieces = [trend*np.ones((len(a),1,1)),trend*t[:,None,None],patch,patch*limb[:,None,None]]
    if case=='curvature':
        pieces.append(patch*(limb**2)[:,None,None])
    if case=='time':
        pieces.append(trend*(t**2)[:,None,None])
    b = np.concatenate(pieces,axis=2)
    return b, -a[:,None,None]*trend


def linear_map(b,stationary):
    mat = b.reshape(-1,b.shape[-1])
    q,r,_ = qr(mat,mode='economic',pivoting=True)
    r = np.abs(np.diag(r))
    q = q[:,r>r[0]*1.e-11]
    x = stationary.reshape(-1,len(VEL))
    # If P varies across simulations, projected responses are still linear in P.
    proj = x-q@(q.T@x)
    return proj,q


def blocks(n):
    return np.arange(n)//3


class Test:
    def __init__(self,d,case):
        self.d = d
        self.depth = d.depth.to_numpy()
        self.block = blocks(len(d))
        self.oot = self.depth==0
        self.b,self.e = design(d,case)
        self.proj,self.q = linear_map(self.b,self.e)
        self.weights = []
        masks = [np.ones(len(d),bool)]+[self.block!=k for k in np.unique(self.block)]
        for j,m in enumerate(masks):
            loc = self.proj if not j else linear_map(self.b[m],self.e[m])[0]
            self.weights.append((m,loc.T,loc.T@loc))

    def solve(self,Y):
        """Refit both the disk template and nuisance projection for every deletion."""
        coef = []
        for m,l,gram in self.weights:
            p = Y[m&self.oot].mean(axis=0)
            s = Y[m].reshape(l.shape[1],-1)
            den = np.sum(p*(gram@p),axis=0)
            num = np.sum(p*(l@s),axis=0)
            coef.append(num/den)
        values = np.asarray(coef)
        err = values[1:].std(axis=0)*np.sqrt(len(values)-2)
        return values[0],err,values[1:]

    def summary(self,night,name,case,n,A):
        y = (1-self.depth[:,None])*A
        f,err,omit = self.solve(y[:,:,None])
        p = y[self.oot].mean(axis=0)
        x = self.proj@p
        z = y.ravel()-self.q@(self.q.T@y.ravel())
        info = x@x
        numerator = x@z
        power = np.sum((self.depth[:,None]*p)**2)
        slope = numerator/info
        np.testing.assert_allclose(slope,f[0],atol=1.e-10)
        ans = dict(case=case,night=night,mask=name,lines=n,inside=sum(~self.oot),outside=sum(self.oot),
                   rank=self.q.shape[1],coefficient=slope,error=err[0],z=slope/err[0],
                   minimum=omit.min(),maximum=omit.max(),retained=info/power,
                   projected_power=info,base_sse=z@z,fit_sse=z@z-numerator**2/info)
        return ans,omit[:,0]


def run():
    rows,forecasts,omitted = [],[],[]
    for case in CASES:
        results = {}
        for night in (11,31):
            d = table(night,case)
            test = Test(d,case)
            for mask in MASKS:
                n,A = profile(d,mask,case)
                row,values = test.summary(night,mask,case,n,A)
                rows.append(row)
                results[night,mask] = row
                for j,v in enumerate(values):
                    omitted.append(dict(case=case,night=night,mask=mask,block=j,coefficient=v))
        train = results[11,'Fe']
        beta = train['coefficient']
        for target in MASKS:
            other = results[31,target]
            relative = (2*other['coefficient']-beta)*beta*other['projected_power']/other['base_sse']
            success = train['z']>3 and other['z']>3 and relative>0
            forecasts.append(dict(case=case,mask=target,train=beta,observed=other['coefficient'],
                                  error_reduction=relative,passed=success))
    for name,r in [('coefficients',rows),('forecasts',forecasts),('omissions',omitted)]:
        pd.DataFrame(r).to_csv(ROOT/(name+'.csv'),index=False,float_format='%.13g')
    print(pd.DataFrame(rows).query("case=='primary'").round(5).to_string(index=False))
    print(pd.DataFrame(forecasts).query("mask=='Ni+Ti'").round(5).to_string(index=False))


if __name__=='__main__':
    run()
