"""Injection/recovery benchmark, run only after both time splits are scored."""
from stack import *
from test import fn,RESULT
from datetime import datetime,timezone
import time,traceback
AMPLITUDES=np.array([.002,.005,.01,.02,.05,.10,.20,.50])
def proposals(seed):
    # Sparse positions are at least 235 grid pixels apart. Leave clearance
    # for the orbital motion, smearing and the continuum filter.
    rng=np.random.default_rng(seed)
    guard=ndi.minimum_filter1d((MASK&SCAN).astype(int),361)
    choices=np.arange(200,N-200,275)
    choices=choices[guard[choices]>0]
    assert len(choices)>=160
    loc=rng.choice(choices,size=160,replace=False)+rng.uniform(-.48,.48,size=160)
    return loc,np.repeat(AMPLITUDES,20)
def inject(y,loc,peak,v,relative,sigma):
    # Unit peak is defined relative to the local block-median stellar flux
    # before velocity smearing. Flux integrates over a finite exposure.
    scale=block(np.where((y!=0)&np.isfinite(y)&MASK,y,np.nan),np.nanmedian)
    out=y.copy()
    for i,(vel,disp,width) in enumerate(zip(v,relative,sigma)):
        center=loc+vel/STEP
        h=int(np.ceil(max(abs(disp))+5*width+1))
        j=np.rint(center).astype(int)[:,None]+np.arange(-h,h+1)
        prof=np.exp(-.5*((j[:,:,None]-center[:,None,None]-disp)/width)**2).mean(axis=-1)
        out[i,j]+=prof*peak[:,None]*scale[i,j]
    return out
def one(planet,seed):
    if not fn(planet,'late').with_suffix('.json').exists():raise RuntimeError('No validation yet')
    loc,amp=proposals(seed)
    records=pd.DataFrame(dict(planet=planet.pl_name,idx_injected=loc,amplitude=amp))
    # Compare each injected peak to the fifth-best unmodified early peak.
    # This approximates separate single-line injections and avoids ranking
    # the 160 simulated emitters against one another.
    prior=pd.read_csv(fn(planet,'early'))
    threshold=prior.score.min()
    for split in ['early','late']:
        q=data_for(planet,split)
        m,y=load(q)
        v,relative,sigma=orbit(planet,m)
        y=inject(y,loc,amp,v,relative,sigma)
        z,good,_=reduce_spectra(y)
        f=correlate(z,good,relative,sigma)
        score,n=curve(f,v)
        if split=='early':
            cand=np.rint(loc).astype(int)[:,None]+np.arange(-3,4)
            measured=score[cand]
            idx=cand[np.arange(len(loc)),np.argmax(np.where(np.isfinite(measured),measured,-1.e9),axis=1)]
            records['idx_found']=idx
            records['threshold']=threshold
            records['early']=score[idx]
            records['selected']=score[idx]>=threshold
        else:
            # Empirical late wavelength reference uses the unmodified stack.
            with np.load(SCR/(label(planet.pl_name)+'_late.npz')) as d:background=d['score']
            records['late']=score[idx]
            records['p_wave']=[p_rate(background,x) for x in score[idx]]
            need=np.flatnonzero(records.selected&(records.p_wave*65<=.05))
            pv=np.ones(len(amp))
            for n0 in range(0,len(need),8):
                ix=need[n0:n0+8]
                shuffled=controls(f,v,idx[ix])
                for i,h in zip(ix,shuffled):
                    if np.isfinite(h).sum()>=10000:pv[i]=p_upper(h,score[idx[i]])
            records['p_shuffle']=np.where(records.selected&(records.p_wave*65<=.05),pv,np.nan)
            records['qualified']=records.selected&(records.p_wave*65<=.05)&(pv*65<=.05)
    return records
def run():
    cat=pd.read_csv(ROOT/'orbits.csv')
    failed=set()
    while True:
        pending=0
        for i,p in enumerate(cat.itertuples()):
            out=RESULT/(label(p.pl_name)+'_injections.csv')
            if out.exists() or i in failed:continue
            if not fn(p,'late').with_suffix('.json').exists():pending+=1;continue
            try:
                d=one(p,841370+i)
                d.to_csv(out,index=False)
                print(p.pl_name,'recovered',int(d.qualified.sum()),flush=True)
            except Exception:
                traceback.print_exc()
                failed.add(i)
        if not pending or '--watch' not in sys.argv:break
        if datetime.now(timezone.utc)>=datetime(2026,12,16,0,20,tzinfo=timezone.utc):break
        time.sleep(150)
if __name__=='__main__':run()
