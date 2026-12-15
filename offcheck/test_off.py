"""Use only ON trajectories to test for narrowband power off target."""
import numpy as np
import pandas as pd
from scipy.special import ndtri
from scipy.stats import rankdata
from archive_index import ROOT,read

FAMILY=24
ALPHA=.05/FAMILY
TRIALS=100000
FRACTIONS=[0,.01,.02,.05,.10,.20,.50,1.]

def track(q,h,scan,kind='quadratic'):
    x=q.center_time.to_numpy()
    y=q.channel.to_numpy()
    t=h.start_seconds.iloc[scan]+(np.arange(16)+.5)*h.tsamp.iloc[0]
    if kind=='local':
        j=min(scan//2,1)
        p=np.polynomial.Polynomial.fit(x[j:j+2],y[j:j+2],1)
    elif kind=='global_line':
        p=np.polynomial.Polynomial.fit(x,y,1)
    else:
        p=np.polynomial.Polynomial.fit(x,y,2)
    return p(t)

def profile(row,center,sig):
    mid=int(round(center))
    separation=max(9.,8*sig)
    m=int(np.ceil(separation+4*sig+.5))
    x=np.arange(-m,m+1)+mid-center
    response=lambda delta:np.exp(-.5*((x-delta)/sig)**2)
    core=response(0)
    sky=response(-separation)+response(separation)
    weights=core-core.sum()/sky.sum()*sky
    weights/=weights@core
    # Dividing by the unmodified median means injections add exactly their
    # fractional peak heights in this coordinate system.
    raw=row.astype(float)
    contrast=np.correlate(raw/np.median(raw),weights,mode='valid')
    offset=np.arange(len(contrast))+m-mid
    score=ndtri((rankdata(contrast)-.5)/len(contrast))
    return offset,contrast,score

def align(rows):
    lo=max(x[0][0] for x in rows)
    hi=min(x[0][-1] for x in rows)
    assert lo<0<hi
    a=np.stack([z[lo-o[0]:hi-o[0]+1] for o,v,z in rows])
    return np.arange(lo,hi+1),a

def inject(rows,offset,amount):
    z=[]
    for o,v,rank in rows:
        pos=offset-o[0]
        # Compare with this time row's original empirical distribution.
        n=len(v)
        below=np.searchsorted(np.sort(v),v[pos]+amount,side='left')
        z.append(ndtri(np.minimum((below+.5)/n,1-.5/n)))
    return np.array(z)

def metrics(rows,rng,name,tag,height):
    off,z=align(rows)
    k=np.flatnonzero(off==0).item()
    n=len(rows)
    blocks=z.reshape(n//4,4,len(off)).sum(axis=1)
    total=blocks.sum(axis=0)/np.sqrt(n)
    null=np.sum([g[rng.integers(len(off),size=TRIALS)] for g in blocks],axis=0)/np.sqrt(n)
    observed=total[k]
    p1=np.mean(total>=observed)
    p2=(1+np.sum(null>=observed))/(TRIALS+1)
    share=(blocks[:,k]>0).mean()
    local=(abs(off)<=200)
    cut=max(np.sort(total)[-int(np.ceil(len(off)*ALPHA))],
            np.sort(null)[-int(np.ceil((TRIALS+1)*ALPHA-1))])
    result=dict(candidate=name,test=tag,n_rows=n,score=observed,n_offsets=len(off),
        rank=int(np.sum(total>=observed)),p_frequency=p1,p_blocks=p2,
        p_upper_local=np.mean(total[local]>=observed),positive_blocks=share,
        family_adjusted=min(1.,FAMILY*max(p1,p2)),passed=max(p1,p2)<ALPHA and share>=.75,
        median_ON_height=height,diagnostic_threshold=cut)
    if tag=='last':
        result['passed']=False
    # Shifted trials cover all allowed displacements outside the original core.
    controls=off[abs(off)>20]
    recovered=[]
    for frac in FRACTIONS:
        trial=inject(rows,controls,height*frac)
        positive=(trial.reshape(n//4,4,len(controls)).sum(axis=1)>0).mean(axis=0)
        detected=(trial.sum(axis=0)/np.sqrt(n)>cut)&(positive>=.75)
        recovered.append(dict(candidate=name,test=tag,fraction=frac,n=len(controls),power=detected.mean()))
    return result,recovered

def run():
    frames,meta=read()
    fits=pd.read_csv(ROOT/'on_fits.csv')
    rng=np.random.default_rng(873142)
    results=[]
    detail=[]
    recovery=[]
    diagnostics=[]
    spectra=[]
    for name,q in fits.groupby('candidate'):
        h=meta[meta.candidate==name]
        raw=frames[name]
        width=np.hypot(q.width_bins.median(),.35)
        heights=[]
        for r in q.itertuples():
            path=r.channel+(np.arange(16)-7.5)*r.drift_bins
            for line,cen in zip(raw[r.scan],path):
                offset,ct,_=profile(line,cen,width)
                heights.append(ct[offset==0].item())
        height=np.median(heights)
        tests={}
        for j in [1,3,5]:
            path=track(q,h,j)
            tests[j]=[profile(v,c,width) for v,c in zip(raw[j],path)]
            for i,(o,v,z) in enumerate(tests[j]):
                t=h.start_seconds.iloc[j]+(i+.5)*h.tsamp.iloc[j]
                detail.append(dict(candidate=name,scan=j,source=h.source.iloc[j],time_row=i,time_s=t,
                    predicted_bin=path[i],freq_MHz=h.low_MHz.iloc[j]+(path[i]+1)*h.channel_hz.iloc[j]*1e-6,
                    width_bins=width,contrast=v[o==0][0],rank_score=z[o==0][0]))
        for tag,scans in [('first',[1]),('second',[3]),('both',[1,3]),('last',[5])]:
            rows=sum([tests[j] for j in scans],[])
            r,injected=metrics(rows,rng,name,tag,height)
            results.append(r)
            recovery.extend(injected)
            off,z=align(rows)
            for shift,score in zip(off,z.sum(axis=0)/np.sqrt(len(rows))):
                if abs(shift)<=60:
                    spectra.append(dict(candidate=name,test=tag,offset=shift,score=score))
            for variant in ['interior','local','global_line','narrow','wide','reverse']:
                trial=[]
                for j in scans:
                    p=track(q,h,j,variant)
                    if variant=='reverse':
                        p=p[::-1]
                    sig=width*{'narrow':.65,'wide':1.65}.get(variant,1)
                    v=[profile(line,c,sig) for line,c in zip(raw[j],p)]
                    if variant=='interior':
                        v=v[2:-2]
                    trial.extend(v)
                delta,test=align(trial)
                y=test.sum(axis=0)/np.sqrt(len(test))
                v=y[delta==0].item()
                diagnostics.append(dict(candidate=name,test=tag,variant=variant,score=v,
                                        rank=int((y>=v).sum()),n_offsets=len(y)))
    for key,rows in [('verdicts',results),('row_scores',detail),('sensitivity',recovery),
                     ('robustness',diagnostics),('local_profiles',spectra)]:
        pd.DataFrame(rows).to_csv(ROOT/(key+'.csv'),index=False,float_format='%.13g')
    print(pd.DataFrame(results).round(5).to_string(index=False))

if __name__=='__main__':
    run()
