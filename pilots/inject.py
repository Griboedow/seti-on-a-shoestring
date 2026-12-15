"""Insert artificial photon pairs before matching. Repeat the full selection and veto."""
from pairs import (BINS,ROOT,CAL,STARS,read,verify,delay,probability,measure,
                   combine,histogram,np,pd,sys,time)
FIELDS=['t','pi','det','gti']
LEVELS=[4,8,16,32,64]
REPS=64
RAND=130509

def key(data):
    c,u,_=delay(*(data[k] for k in FIELDS))
    return c*49+u

def reduce_counts(hist):
    ii=np.flatnonzero(hist)
    code=ii//49
    count=np.bincount(code,hist[ii],minlength=BINS).astype(np.int64)
    unit=np.zeros(BINS,dtype=np.int64)
    np.bitwise_or.at(unit,code,np.left_shift(np.int64(1),ii%49))
    return count,unit

def merge(old,new):
    a={k:np.concatenate([old[k],new[k]]) for k in FIELDS}
    ix=np.argsort(a['t'],kind='stable')
    return {k:x[ix] for k,x in a.items()}

def change(old,new,base):
    # A decision uses four consecutive events. Three unmodified photons on
    # either side of every insertion suffice. Boundary errors cancel exactly.
    n=len(old['t'])
    ix=np.searchsorted(old['t'],new['t'],side='left')
    # Include the following side of long runs of equal times (stable merge).
    ix=np.r_[ix,np.searchsorted(old['t'],new['t'],side='right')]
    j=np.unique((ix[:,None]+np.arange(-3,3)).ravel())
    j=j[(j>=0)&(j<n)]
    small={k:old[k][j] for k in FIELDS}
    removed=key(small)
    added=key(merge(small,new))
    delta=np.bincount(added,minlength=BINS*49)-np.bincount(removed,minlength=BINS*49)
    hist=base+delta
    assert (hist>=0).all()
    return reduce_counts(hist)

def insert(data,code,toss,detectors,exposure):
    # One attempted pair has an arrival time uniform in the scheduled
    # exposure. Gaps and visits with a shorter actual exposure lose trials.
    width=data['hi']-data['lo']
    cum=np.cumsum(width)
    if not len(cum) or not len(data['det']):return
    position=toss*max(exposure,cum[-1])
    i=np.searchsorted(cum,position,side='right')
    ok=i<len(cum)
    i=i[ok]
    t=data['hi'][i]-(cum[i]-position[ok])
    det=data['det'][(detectors[ok]*len(data['det'])).astype(int)]
    # Delay at bin centre, no extra time jitter or energy error.
    dt=(36.+8*(code%512))*1.e-6
    keep=t+dt<data['hi'][i]
    if not keep.any():return
    t=t[keep];i=i[keep];det=det[keep]
    pi=[160,80] if code<512 else [80,160]
    return dict(t=np.column_stack([t,t+dt]).ravel(),gti=np.repeat(i,2),
                pi=np.tile(pi,len(t)),det=det.ravel())

def simulate(rows,codes,rng):
    # For each trial, shorter trains use the first N pulses of the same stream.
    m=len(rows)
    sched=rows.exposure.to_numpy(dtype=float)
    shape=(len(codes),max(LEVELS))
    observation=rng.choice(m,size=shape,p=sched/sched.sum())
    tick=rng.random(shape)
    channel=rng.random((*shape,2))
    t=(len(LEVELS),len(codes))
    raw=np.zeros((*t,BINS),np.int64)
    seen=np.zeros_like(raw)
    bits=np.zeros_like(raw)
    landed=np.zeros(t,dtype=int)
    initial=np.zeros(BINS,dtype=np.int64)
    usable=events=0
    for j,row in enumerate(rows.itertuples()):
        if row.status!='ok':continue
        usable+=1
        data=read(row.obsid)
        events+=len(data['t'])
        h=np.bincount(key(data),minlength=BINS*49)
        a,b=reduce_counts(h)
        initial+=a
        raw+=a
        seen+=(a>0)
        # Keep bits from unaffected visits via a per-visit workspace.
        vbits=np.broadcast_to(b,bits.shape).copy()
        for r,code in enumerate(codes):
            indices=np.flatnonzero(observation[r]==j)
            if not len(indices):continue
            for z,amplitude in enumerate(LEVELS):
                ii=indices[indices<amplitude]
                if not len(ii):continue
                new=insert(data,code,tick[r,ii],channel[r,ii],sched[j])
                if new is None:continue
                landed[z,r]+=len(new['t'])//2
                x,y=change(data,new,h)
                raw[z,r]+=x-a
                seen[z,r]+=(x>0).astype(int)-(a>0)
                vbits[z,r]=y
        bits|=vbits
    return raw,seen,np.bitwise_count(bits),landed,initial,dict(scheduled=m,usable=usable,events=events)

def files(side):
    d=pd.read_csv(ROOT/f'{side}_files.csv',dtype={'obsid':str})
    return d.merge(CAL[['obsid','exposure']],validate='one_to_one')

def counts(side):
    total=np.zeros(BINS,dtype=np.int64)
    for r in files(side).itertuples():
        if r.status=='ok':total+=histogram(read(r.obsid))[0]
    return total

def run():
    verify()
    rng=np.random.default_rng(RAND)
    early,late=files('early'),files('late')
    bg=probability(counts('blank'))[1]
    pool=counts('late')
    out=[]
    for src in STARS.index:
        codes=BINS//REPS*np.arange(REPS)+rng.integers(0,BINS//REPS,REPS)
        a=simulate(early.loc[early.source==src],codes,rng)
        b=simulate(late.loc[late.source==src],codes,rng)
        others=probability(pool-b[4])[1]
        for (z,r),vin in np.ndenumerate(a[3]):
            j=codes[r]
            def score(v,pred):
                return measure(src,*(q[z,r] for q in v[:3]),v[5],pred)
            first=score(a,None)
            second=score(b,j)
            correct=first.get('code')==j
            strong=second['eligible'] and 36*second['tail']<=.05
            clear=bg[j]>.05 and others[j]>.05
            out.append(dict(source=src,code=j,pairs=LEVELS[z],early_landed=vin,late_landed=b[3][z,r],
                            selected=correct,confirmed=strong,clear=clear,recovered=correct and strong and clear))
        print(len(out)//(len(LEVELS)*REPS),STARS.loc[src,'name'],a[5]['events'],b[5]['events'],flush=True)
    s=pd.DataFrame(out)
    s.to_csv(ROOT/'trials.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    q=s.groupby('pairs').agg(trials=('source','size'),**{k:(k,'sum') for k in
                     ['early_landed','late_landed','selected','confirmed','clear','recovered']})
    q.to_csv(ROOT/'power.csv')
    s.groupby(['source','pairs']).recovered.sum().unstack().to_csv(ROOT/'by_star.csv')
    print(q.to_string())
    verify()

if __name__=='__main__':
    if '--watch' in sys.argv:
        while not (ROOT/'validation.csv').exists():time.sleep(60)
    run()
