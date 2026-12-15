"""Inject total power in the 18 s spectra, then repeat both stages of detection."""
from experiment import *
from velocities.model import ensemble

# Each of 16 batches includes two examples of each integrated power.
AMPLITUDES=np.array([0.,.25,.5,1.,2.,4.,8.,16.,32.])
BATCHES=16
N=2*len(AMPLITUDES)
TABLE=table()
DNU=-1.e6*float(TABLE.foff.iloc[0])

def offsets(nominal,actual):
    """Approximate the best unknown constant using only early ON geometry.

    Take the maximum of idealized rectangular-profile overlaps. This is a
    centring aid for injections, never a change to the searched frequencies.
    """
    s=nominal[:24:2].reshape(1,-1,3)
    a=actual[:,:24:2].reshape(len(actual),-1,3)
    x=CENTER*(a[:,:,1]-s[:,:,1])/s[:,:,1]
    aa=np.maximum(abs(np.diff(a[:,:,[0,2]],axis=2)[:,:,0])*CENTER,DNU)
    ss=np.maximum(abs(np.diff(s[:,:,[0,2]],axis=2)[:,:,0])*CENTER,DNU)
    w=(aa+ss)/(2*s[:,:,1])
    v=abs(aa-ss)/(2*s[:,:,1])
    # Equal weight per exposure after matching to a unit-norm nominal kernel.
    slopes=s[:,:,1]/(aa*np.sqrt(ss))
    pivot=np.concatenate([x-w,x-v,x+v,x+w],axis=1)
    events=np.concatenate([slopes,-slopes,-slopes,slopes],axis=1)
    order=np.argsort(pivot,axis=1)
    abscissa=np.take_along_axis(pivot,order,axis=1)
    gradient=np.cumsum(np.take_along_axis(events,order,axis=1),axis=1)
    overlap=np.cumsum(gradient[:,:-1]*np.diff(abscissa,axis=1),axis=1)
    return abscissa[np.arange(len(a)),1+overlap.argmax(axis=1)]

def trials():
    rng=np.random.default_rng(2026121508)
    with np.load(SCR/'paths.npz') as v:
        t=v['mjd']
        model={k:v[k] for k in FRAMES}
    count=N*BATCHES
    # Reuse the same trials for each frame and uncertainty scenario.
    freq=CENTER+(np.arange(N)+.5-N/2)*10500+rng.uniform(-850,850,(BATCHES,N))
    amp=np.array([rng.permutation(np.tile(AMPLITUDES,2)) for _ in range(BATCHES)])
    assert np.min(np.diff(freq,axis=1))>8600
    draws=ensemble(count,seed=219134)
    for k in FRAMES:
        origin=model[k]
        alignments=[('exact',origin[None,:,:,:],np.zeros(count),.80)]
        if k!='system':
            truth=frequency_ratio(t,k,draws=draws)
            off=offsets(origin,truth)
            # Shift the unknown source frequency once so the most responsive
            # early piece lies near the assigned reference frequency.
            alignments.append(('uncertain',truth/(1+off[:,None,None,None]/CENTER),off,.80))
        if k=='system':
            alignments.append(('wide',origin[None,:,:,:],np.zeros(count),2.40))
        for mode,truth,off,sigma in alignments:
            for n in range(BATCHES):
                sub=slice(n*N,(n+1)*N)
                yield dict(body=k,mode=mode,batch=n,reference=freq[n],amp=amp[n],sigma=sigma,
                    origin=origin,offset=off[sub],actual=truth if len(truth)==1 else truth[sub])

def observe(row,task,baseline):
    # Signals far outside their assigned windows have no local response.
    # Omit them from this batch so they cannot impersonate another injection.
    with np.load(SCR/(row.key+'.npz')) as src:
        power=src['power']
        first=1.e6*src['frequency_MHz'][0]
    f=task['reference']
    total=np.zeros(len(GRID))
    a=task['actual'][:,row.Index]
    expected=task['origin'][row.Index]
    changed=False
    for i,y in enumerate(power):
        model=expected[i]
        drift=a[:,i]
        centres=drift[:,1]*f
        keep=(np.abs(centres-model[1]*f)<3400.)&(task['amp']>0)
        if keep.any():
            changed=True
            _,scale=normalize(y)
            loc=(centres[keep]-first)/DNU
            width=np.abs(drift[:,2]-drift[:,0])*f/DNU
            size=int(np.ceil(width.max()/2+6*task['sigma']+1))
            j=np.rint(loc).astype(int)[:,None]+np.arange(-size,size+1)
            assert j.min()>0 and j.max()<len(y) and np.min(np.diff(loc),initial=1000)>2*size
            strength=task['amp'][keep]*scale[np.rint(loc).astype(int)]
            shape=line(j-loc[:,None],width[keep,None],task['sigma'])
            assert np.allclose(shape.sum(axis=1),1.,atol=.00002)
            y[j]+=strength[:,None]*shape
        z,_=normalize(y)
        total+=row_score(z,first,DNU,model)
    if not changed:
        assert np.max(abs(robust(total)-baseline))<.002
        return baseline
    return robust(total).astype('f4')

def base_cubes():
    tag=json.loads((ROOT/'early.json').read_text())['cache']
    assert json.loads((ROOT/'late.json').read_text())['cache']==tag
    loc=SCR/'processed'/tag
    for k in FRAMES:
        yield k,np.stack([np.load(loc/(key+'.npy'),mmap_mode='r')[FRAMES.index(k)] for key in TABLE.key])

def evaluate_injections(task,baseline,reference):
    arr=baseline.copy()
    for row in TABLE.iloc[::2].itertuples():
        arr[row.Index]=observe(row,task,baseline[row.Index])
    s=session_scores(arr.reshape(8,6,len(GRID)))
    early=aggregate(s[:4])[2]
    on,off,diff=aggregate(s[4:])
    a,b,d=reference[1]
    threshold=reference[0][2][select(reference[0][2])[-1]]
    # Restrict association to half the largest early sweep or 6 Hz.
    e=task['origin'][:24:2]
    radius=max(6.,np.max(np.abs(e[:,:,2]-e[:,:,0]))*CENTER*.5)
    results=[]
    for i,f in enumerate(task['reference']):
        idx=np.flatnonzero(abs(GRID-f)<=radius)
        j=idx[np.argmax(early[idx])]
        found=early[j]>=threshold
        pn=percentile(a,on[j]);pf=percentile(b,off[j]);pc=percentile(d,diff[j])
        support=int((s[4:,2,j]>0).sum())
        qualified=bool(found and support>=3 and pf>.01 and max(pn,pc)*12<=.05)
        results.append(dict(frame=task['body'],mode=task['mode'],batch=task['batch'],trial=i,
            amplitude=task['amp'][i],sigma=task['sigma'],reference_hz=f,offset_hz=task['offset'][i],
            radius_hz=radius,selected_hz=GRID[j],threshold=threshold,early=early[j],selected=found,
            late=diff[j],rank_on=pn,rank_off=pf,rank_contrast=pc,positive_sessions=support,passes=qualified))
    return pd.DataFrame(results)

def main():
    loc=SCR/'injections';loc.mkdir(exist_ok=True)
    assert json.loads((ROOT/'late.json').read_text())['inputs']==inputs()
    tag=file_hash(__file__)[:10]
    gen=base_cubes()
    current=None
    frames=[]
    for task in trials():
        body=task['body']
        if body!=current:
            current,baseline=next(gen)
            assert current==body
            s=session_scores(baseline.reshape(8,6,len(GRID)))
            reference=[aggregate(s[:4]),aggregate(s[4:])]
            for i,name in enumerate(('early','late')):
                with np.load(SCR/(name+'_totals.npz')) as z:
                    assert np.allclose(z['total'][:,FRAMES.index(body)],reference[i],atol=2.e-5)
        dest=loc/f"{tag}_{body}_{task['mode']}_{task['batch']:02d}.csv"
        if not dest.exists():
            out=evaluate_injections(task,baseline,reference)
            out.to_csv(dest.with_suffix('.tmp'),index=False)
            dest.with_suffix('.tmp').replace(dest)
            print(datetime.now(timezone.utc).isoformat(timespec='seconds'),dest.name,int(out.passes.sum()),flush=True)
        frames.append(pd.read_csv(dest))
        if '--one' in sys.argv:return
    q=pd.concat(frames,ignore_index=True)
    summ=q.groupby(['frame','mode','amplitude'],as_index=False).agg(
        n=('passes','size'),selected=('selected','sum'),passed=('passes','sum'))
    assert (summ.n==2*BATCHES).all()
    q.to_csv(ROOT/'injections.csv',index=False,float_format='%.13g')
    summ.to_csv(ROOT/'sensitivity.csv',index=False)
    print(summ.pivot(index=['frame','mode'],columns='amplitude',values='passed').to_string())
if __name__=='__main__':main()
