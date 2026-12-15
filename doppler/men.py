"""Use the first 106 nights to predict terrestrial-frame structure in the later 107."""
from stack import *

def model():
    cat=pd.read_csv(ROOT/'orbits.csv')
    p=cat[cat.pl_name=='pi Men c'].iloc[0]
    early=pd.read_csv(ROOT/'results/pi_Men_c_early.csv')
    m,f,v,_,_=filtered(p,data_for(p,'early'))
    l,z,w,_,_=filtered(p,data_for(p,'late'))
    idx=early.idx.to_numpy()
    a=shift_rows(z,w,idx)
    observations=[]
    # Diagnostic region chosen after inspecting both halves. Include broad
    # margins to cover all wavelength shifts along the trial orbit.
    support=np.flatnonzero((WAVE>5965)&(WAVE<5982))
    q=np.arange(support[0]-60,support[-1]+61)
    spectra=pd.DataFrame(dict(air_A=WAVE[q]))
    for key,k in [('ground',1.),('stellar',0.),('reverse',-1.)]:
        b=shift_rows(f,k*m.berv.to_numpy(),q)
        ok=np.isfinite(b).sum(axis=0)
        ref=np.where(ok>=.5*len(m),np.nansum(b,axis=0)/np.maximum(ok,1),np.nan)
        spectra[key+'_early']=ref
        c=shift_rows(z,k*l.berv.to_numpy(),q)
        n=np.isfinite(c).sum(axis=0)
        test=np.where(n>=.5*len(l),np.nansum(c,axis=0)/np.maximum(n,1),np.nan)
        spectra[key+'_late']=test
        expected=np.interp(idx[None,:]+w[:,None]-k*l.berv.values[:,None],q,ref)
        both=np.isfinite(expected)&np.isfinite(a)
        for j,r in enumerate(early.itertuples()):
            x=expected[both[:,j],j];y=a[both[:,j],j]
            observations.append(dict(frame=key,rank=r.rank,air_A=r.air_A,n=len(x),
              observed=y.sum()/np.sqrt(len(x)),predicted=x.sum()/np.sqrt(len(x)),
              residual=(y-x).sum()/np.sqrt(len(x)),correlation=np.corrcoef(x,y)[0,1],
              rms_ref=np.std(x),rms_observed=np.std(y),rms_residual=np.std(y-x)))
    out=pd.DataFrame(observations)
    out.to_csv(ROOT/'men_predictions.csv',index=False,float_format='%.10g')
    valid=spectra[(spectra.air_A>=5966)&(spectra.air_A<=5980)].copy()
    valid.to_csv(ROOT/'men_spectra.csv',index=False,float_format='%.11g')
    print(out.round(3).to_string(index=False))
    for k in ('ground','stellar','reverse'):
        print(k,valid[k+'_early'].corr(valid[k+'_late']))
if __name__=='__main__':model()
