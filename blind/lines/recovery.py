"""Resample exposure residuals and add smooth light before fitting."""
import numpy as np
import pandas as pd
from fit import ROOT, Test, table, profile, VEL

DRAWS = 2048
SEED = 189733
KEYS = ['train','test','Ni','Ti']


def model(test,A,sign,kind):
    d = test.depth[:,None,None]
    y = (1-d[:,:,0])*A
    base = (test.q@(test.q.T@y.ravel())).reshape(y.shape)
    out = base[:,:,None]+(y-base)[:,:,None]*sign[:,None,:]
    if kind=='moving':
        # A local 10 percentage point deepening of a photospheric line,
        # sampled continuously rather than on the fitted knots.
        v = VEL[None,:]-test.d.velocity.values[:,None]
        return out-d*(.1*np.exp(-.5*(v/2.5)**2))[:,:,None]
    return out*(1-d)/(1-d+float(kind)*d)


def assess(f,z):
    # Positive improvement over zero requires 0 < train < 2 * test.
    return ((z['train']>3)&(z['test']>3)&(f['train']<2*f['test'])&(f['Ni']>0)&(f['Ti']>0))


def main():
    rng = np.random.default_rng(SEED)
    fits = {}
    for night in (11,31):
        d = table(night,'primary')
        test = Test(d,'primary')
        sign = rng.choice([-1.,1.],size=(test.block.max()+1,DRAWS))[test.block]
        a = {k:profile(d,k)[1] for k in (['Fe'] if night==11 else ['Ni','Ti','Ni+Ti'])}
        fits[night] = (test,sign,a)
    out = []
    for kind in ['0','0.1','0.5','1','moving']:
        f,z,stats = {},{},{}
        for key,(night,mask) in zip(KEYS,[(11,'Fe'),(31,'Ni+Ti'),(31,'Ni'),(31,'Ti')]):
            test,sign,a = fits[night]
            y = model(test,a[mask],sign,kind)
            estimate,error,_ = test.solve(y)
            f[key] = estimate
            z[key] = estimate/error
            lo,mid,hi = np.quantile(estimate,[.025,.5,.975])
            stats.update({key+'_low':lo,key+'_median':mid,key+'_high':hi,key+'_passed':(z[key]>3).sum()})
        out.append(dict(model=kind,draws=DRAWS,passed=assess(f,z).sum(),**stats))
    df = pd.DataFrame(out)
    df.to_csv(ROOT/'recovery.csv',index=False,float_format='%.12g')
    print(df.round(5).to_string(index=False))


if __name__=='__main__':
    main()
