"""Verify the projected likelihood against the complete two-dimensional densities."""
from levels import *
from scipy.stats import multivariate_normal

def verify():
    rng=np.random.default_rng(550)
    t=56800+np.arange(10)*182.625
    amplitudes=np.array([0,0,1,1,0,1,1,0,1,0])
    lo=np.array([13.,9.]);hi=np.array([14.1,10.7])
    err=rng.uniform(.09,.17,(10,2))
    flux=lo+amplitudes[:,None]*(hi-lo)+rng.normal(size=err.shape)*err
    model=fit(t,flux,err)
    assert model["eligible"] and model["high_count"]==5
    p=.4
    v,l=project(flux,err,lo,hi)
    analytic=advantage(v,l,p)
    direct=0.
    for f,e in zip(flux,err):
        c=np.diag(e**2)
        a=multivariate_normal.logpdf(f,lo,c)+np.log1p(-p)
        b=multivariate_normal.logpdf(f,hi,c)+np.log(p)
        d=multivariate_normal.logpdf(f,(1.-p)*lo+p*hi,c+p*(1.-p)*np.outer(hi-lo,hi-lo))
        direct+=np.logaddexp(a,b)-d
    assert np.isclose(analytic,direct,rtol=1.e-10)
    assert not recurrence(t,np.arange(10)%2==1,t[0])["recurs"]
    result=validate(t+365.25*6,flux,err,model,1234)
    assert result["passes"]
    offset=validate(t+365.25*6,flux+5.,err,model,1234)
    assert not offset["passes"]
    print("Projected and direct likelihoods agree. Alternating orientation and shifted levels rejected.")

if __name__=="__main__":verify()
