"""Chronological replication of three frozen eccentric tracks with an 80-test correction."""
from stack import *
from inject import proposals,inject
from datetime import datetime,timezone
import time,traceback
sys.path.insert(0,str(ROOT.parent/'ellipses'))
from velocity import velocity_kms
OUT=ROOT/'refined'
OUT.mkdir(exist_ok=True)
MODELS={'GJ 436 b':['primary'],'K2-18 b':['primary','sarkis']}
def fingerprint():
    return dict(**ingredients(),**{k:digest(ROOT/k) for k in ('refined.py','inject.py','../ellipses/velocity.py','refined.md')})
def orbit_model(p,m,k):
    b=m.bjd.to_numpy(dtype=float)
    dt=m.exptime.to_numpy()/86400.
    assert np.isfinite(b).all()
    def v(t):return velocity_kms(p.pl_name,t,k,frame='planet')
    center=v(b)
    sample=b[:,None]+dt[:,None]*((np.arange(41)+.5)/41.-.5)
    rel=(v(sample)-center[:,None])/STEP
    sig=C/m.resolution.to_numpy()/2.354820045/STEP
    assert np.isfinite(rel).all() and np.isfinite(sig).all()
    return center,rel,sig
def name(p,k):return label(p.pl_name)+'_'+k
def output(p,k,split):return OUT/(name(p,k)+'_'+split+'.csv')
def test(p,k,split):
    q=data_for(p,split)
    prior=output(p,k,'early')
    late=split=='late'
    if late:
        lock=json.loads(prior.with_suffix('.json').read_text())
        assert lock['inputs']==fingerprint() and lock['early']==digest(prior)
        assert all(output(p,u,'early').with_suffix('.json').exists() for u in MODELS[p.pl_name])
    m,y=load(q)
    v,rel,sig=orbit_model(p,m,k)
    z,g,_=reduce_spectra(y)
    f=correlate(z,g,rel,sig)
    pos,n=curve(f,v)
    ids=pd.read_csv(prior).idx.to_numpy() if late else peaks(pos)
    assert len(ids)==5
    draws=controls(f,v,ids)
    rev,_=curve(f,-v)
    static,_=curve(f,np.zeros_like(v))
    earth,_=curve(f,m.berv.values)
    vel=velocity_stats(p,m,v,rel)
    samples=shift_rows(f,v,ids)
    rows=[]
    for i,j in enumerate(ids):
        x=pos[j]
        pm=p_upper(draws[i],x)
        amount=int(np.isfinite(draws[i]).sum())
        if amount<10000:pm=1.
        pw=p_rate(pos,x)
        rows.append(dict(planet=p.pl_name,model=k,rank=i+1,idx=j,air_A=WAVE[j],split=split,nights=len(m),
            contributors=n[j],score=x,p_wave=pw,p_shuffle=pm,n_perm=amount,adjusted_80=min(1.,80*max(pm,pw)) if late else np.nan,
            reverse_at_line=rev[j],star_at_line=static[j],earth_at_line=earth[j],
            positive_nights=int((samples[:,i]>0).sum()),clipped_nights=int((samples[:,i]>=3.99).sum())))
        vel[f'peak{i+1}']=samples[:,i]
    out=output(p,k,split)
    pd.DataFrame(rows).to_csv(out,index=False)
    vel.to_csv(output(p,k,split+'_nights'),index=False)
    np.savez_compressed(SCR/(name(p,k)+'_'+split+'.npz'),score=pos,wave=WAVE,n=n,reverse=rev,earth=earth,stellar=static)
    out.with_suffix('.json').write_text(json.dumps(dict(planet=p.pl_name,model=k,split=split,inputs=fingerprint(),
             early=digest(prior),n=len(m),tested=int(np.isfinite(pos).sum()),max_score=float(np.nanmax(pos)),
             velocity_span=float(np.ptp(v)),median_smear=float(np.median(np.ptp(rel,axis=1)*STEP))),indent=2))
    print(datetime.now(timezone.utc),p.pl_name,k,split,'saved',flush=True)
def recovery(p,k,seed):
    loc,amp=proposals(seed)
    threshold=pd.read_csv(output(p,k,'early')).score.min()
    d=pd.DataFrame(dict(planet=p.pl_name,model=k,idx_injected=loc,amplitude=amp))
    for split in ['early','late']:
        m,y=load(data_for(p,split))
        v,rel,sig=orbit_model(p,m,k)
        z,g,_=reduce_spectra(inject(y,loc,amp,v,rel,sig))
        f=correlate(z,g,rel,sig)
        score,n=curve(f,v)
        if split=='early':
            cand=np.rint(loc).astype(int)[:,None]+np.arange(-3,4)
            measured=score[cand]
            idx=cand[np.arange(len(loc)),np.argmax(np.where(np.isfinite(measured),measured,-1.e9),axis=1)]
            d['idx_found']=idx
            d['threshold']=threshold
            d['early']=score[idx]
            d['selected']=score[idx]>=threshold
        else:
            with np.load(SCR/(name(p,k)+'_late.npz')) as x:background=x['score']
            d['late']=score[idx]
            d['p_wave']=[p_rate(background,x) for x in score[idx]]
            need=np.flatnonzero(d.selected&(d.p_wave*80<=.05))
            pv=np.ones(len(amp))
            for n0 in range(0,len(need),8):
                ix=need[n0:n0+8]
                shuffled=controls(f,v,idx[ix])
                for i,h in zip(ix,shuffled):
                    if np.isfinite(h).sum()>=10000:pv[i]=p_upper(h,score[idx[i]])
            d['p_shuffle']=np.where(d.selected&(d.p_wave*80<=.05),pv,np.nan)
            d['qualified']=d.selected&(d.p_wave*80<=.05)&(pv*80<=.05)
    d.to_csv(output(p,k,'injections'),index=False)
    print(datetime.now(timezone.utc),p.pl_name,k,'injections',int(d.qualified.sum()),flush=True)
def main():
    cat=pd.read_csv(ROOT/'orbits.csv')
    while True:
        pending=0
        for i,p in enumerate(cat.itertuples()):
            if p.pl_name not in MODELS:continue
            for split in ['early','late']:
                if not all(path(r).exists() for r in data_for(p,split).itertuples()):
                    pending+=1;break
                for k in MODELS[p.pl_name]:
                    if not output(p,k,split).with_suffix('.json').exists():test(p,k,split)
                if split=='late':
                    for k in MODELS[p.pl_name]:
                        if not output(p,k,'injections').exists():recovery(p,k,841370+i)
        if not pending or '--watch' not in sys.argv:break
        if datetime.now(timezone.utc)>=datetime(2026,12,16,0,20,tzinfo=timezone.utc):break
        time.sleep(150)
if __name__=='__main__':main()
