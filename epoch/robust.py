"""Rebuild the template after deliberately changing its starting motion."""
from refine import *

def execute():
    t,f,ids,n=gaia()
    g=R.group.to_numpy()
    spec=prepare(f)
    grid=np.linspace(846.50,869.50,2301)
    results=[]
    for sec in [-.15,0.,.15]:
        r=tracks((t-T0)/(P+sec/86400.)%1)[0]
        allrows=np.array([s(grid*(1+v/C)) for v,s in zip(r,spec)])
        output=np.zeros(len(r))
        for j in np.unique(g):
            z=np.nanmedian(allrows[g!=j],axis=0)
            ok=np.isfinite(z)
            temp=CubicSpline(grid[ok],z[ok],extrapolate=False)
            for i in np.flatnonzero(g==j):
                out=comparison(spec[i],temp,r[i],WAVE>0,0.)
                output[i]=out[0]
                assert not out[-1]
        if sec==0:assert np.max(abs(output-R.rv.to_numpy()))<1.e-4
        yy=dataset()
        yy.loc[yy.inst=='gaia','rv']=output
        q,w,res=evaluate(yy)
        row=summarize(q[None,:]).iloc[0].to_dict()
        row.update(phase_summary(q[None,:],None)[0])
        results.append(dict(initial_change_s=sec,rv_diff=np.std(output-R.rv.to_numpy()),**row))
    out=pd.DataFrame(results)
    out.to_csv(ROOT/'start.csv',index=False,float_format='%.15g')
    print(out[['initial_change_s','rv_diff','period_change_s','advance_cycles','combined_W2']].round(5).to_string(index=False))
    primary=pd.read_csv(ROOT/'fits.csv').query("mode=='joint' and band=='rv' and not elliptic").iloc[0]
    old=pd.read_csv(ROOT.parent/'phase'/'optical.csv')
    old=old[old['product']=='PDCSAP']
    rows=[]
    for a in old.itertuples():
        mid=.5*(a.start_bjd+a.end_bjd)
        delta=(mid-primary.epoch)/primary.period-(mid-T0)/P
        rows.append(dict(sector=a.sector,bjd=mid,start_phase=a.peak2,updated_phase=(a.peak2+delta)%.5,
                     exact_reduction=False,amp=a.amp2))
    t=pd.read_csv(ROOT/'sector.csv').query("product=='pdcsap' and variant=='primary'").iloc[0]
    rows.append(dict(sector=73,bjd=.5*(t['first']+t['last']),start_phase=t.old_peak,updated_phase=t.peak,
                 exact_reduction=True,amp=t.amp))
    pd.DataFrame(rows).to_csv(ROOT/'optical.csv',index=False,float_format='%.14g')
    # Mask an artificial shift and quantify recovery of velocity increments.
    s=np.polyfit(R.added,R.injected-R.rv,1)
    print('injected change slope / intercept',s,'residual rms',np.sqrt(np.mean(R.error_injected**2)))

if __name__=='__main__':execute()
