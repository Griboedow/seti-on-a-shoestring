"""Diagnostic only. Predict the two published binary candidates from other cycles."""
from score import np,pd,ROOT,verify,load,save,DISC,GRID,interp,compare
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

def template(data):
    t,flux,scale=data
    outside=abs(t)>360.
    x=t[outside]/1440.
    y=flux[:,outside]
    y=y-np.median(y,axis=1)[:,None]
    period=LombScargle(x,y[1])
    freq,power=period.autopower(minimum_frequency=.5,maximum_frequency=8.,samples_per_peak=15.)
    peak=freq[power.argmax()]
    lo,hi=peak-.01,peak+.01
    # Fold twice the strongest period to allow unequal eclipse depths.
    def model(f,full=False):
        phase=np.remainder(x*f*.5,1.)
        k=np.floor(phase*240.).astype(int)
        sums=np.array([np.bincount(k,weights=v,minlength=240) for v in y])
        count=np.bincount(k,minlength=240)
        assert count.min()>0
        means=sums/count
        if not full:return np.mean(abs(y[1]-means[1,k]))
        target=np.remainder((t/1440.)*f*.5,1.)
        return np.array([np.interp(target,(np.arange(240)+.5)/240.,v,period=1.) for v in means])
    f=minimize_scalar(model,method='bounded',bounds=(lo,hi),options=dict(xatol=1.e-7)).x
    signal=model(f,True)
    residual=flux-signal
    return 2./f,(t,signal,scale),(t,residual,scale)

def run():
    verify(True)
    rows=[]
    d=pd.read_csv(ROOT/'predictions.csv')
    for r in d[d.tic.isin([320506144,316333039])].itertuples():
        pair=[load(r,k,False) for k in '12']
        p,q=[template(s) for s in pair]
        for half,g in [('approach',DISC),('departure',GRID)]:
            data=[interp(a,g) for a in pair]
            model=[interp(a[1],g) for a in (p,q)]
            rest=[interp(a[2],g) for a in (p,q)]
            frac=np.array([np.std(v[1])/np.std(u[1]) for u,v in zip(data,rest)])
            rows.append(dict(tic=r.tic,half=half,period1=p[0],period2=q[0],score=min(compare(*data)[1]),
                 model=min(compare(*model)[1]),residual=min(compare(*rest)[1]),rms1=frac[0],rms2=frac[1]))
    z=pd.DataFrame(rows)
    print(z.round(4).to_string(index=False))
    save(z,'binaries.csv')

if __name__=='__main__':run()
