"""Fixed signed-delay bins, detector diversity and archive-only validation."""
from retrieve import ROOT,SCR,sha,read,verify,np,pd,sys,time,json
from scipy.stats import binom
BINS=1024
W=64
CODES=np.arange(BINS)
ORDER=np.lexsort((CODES//512,CODES%512))
STARS=pd.read_csv(ROOT/'targets.csv').set_index('source')
CAL=pd.read_csv(ROOT/'visits.csv',dtype={'obsid':str})
COLS=['source','name','code','hard_first','low_us','high_us','scheduled','usable','events','tested_pairs',
      'hits','block','visits','units','tail','coverage','eligible']
LOCK=['protocol.md','source.json','targets.csv','visits.csv','retrieve.py','pairs.py',
      'early_files.csv','early_scores.csv','forecasts.csv']

def delay(t,pi,det,gti):
    # Both temporal neighbours of a pair must be more distant than its own gap.
    # Work in seconds as recorded. TIMEZERO cancels in each difference.
    delta=np.diff(t)
    same=np.diff(gti)==0
    dt=np.where(same,delta,np.inf)
    good=(dt>=32.e-6)&(dt<4128.e-6)
    i=np.flatnonzero(good)
    ext=np.r_[np.inf,dt,np.inf]
    unit=det.astype(np.int16)//10
    hard=pi>=115
    keep=(dt[i]<ext[i])&(dt[i]<ext[i+2])&(unit[i]!=unit[i+1])&(hard[i]!=hard[i+1])
    i=i[keep]
    assert len(i)<2 or np.all(np.diff(i)>1)
    j=1+i
    idx=np.floor((1.e6*delta[i]-32)/8).astype(int)
    assert np.all((idx>=0)&(idx<512))
    code=idx+(~hard[i]).astype(int)*512
    digit=np.minimum(unit[i],unit[j])*7+np.maximum(unit[i],unit[j])
    return code,digit,i

def histogram(data):
    code,pair,_=delay(*(data[k] for k in ['t','pi','det','gti']))
    hist=np.bincount(code,minlength=BINS)
    bits=np.zeros(BINS,dtype=np.int64)
    np.bitwise_or.at(bits,code,np.left_shift(np.int64(1),pair.astype(np.int64)))
    return hist,bits

def combine(a,b):
    if len(a)==0:
        zero=np.zeros(BINS,dtype=int)
        return zero,zero.copy(),zero.copy()
    return a.sum(axis=0),(a>0).sum(axis=0),np.bitwise_count(np.bitwise_or.reduce(b,axis=0))

def probability(counts):
    total=np.repeat(counts.reshape(-1,W).sum(axis=1),W)
    p=binom.sf(counts-1,total,1./W)
    return total,p

def measure(source,counts,n_visit,n_units,meta,pred=None):
    info=dict(source=source,name=STARS.loc[source,'name'],**meta,tested_pairs=int(counts.sum()))
    block,p=probability(counts)
    coverage=meta['usable']*2>=meta['scheduled']
    ok=(counts>=4)&(n_visit>=2)&(n_units>=2)&coverage
    if pred is None:
        candidates=ORDER[ok[ORDER]]
        if not len(candidates):return dict(**info,coverage=coverage,eligible=False)
        pred=int(candidates[np.argmin(p[candidates])])
    x=32+8*(pred%512)
    return dict(**info,code=pred,hard_first=pred<512,low_us=x,high_us=x+8,hits=int(counts[pred]),
        block=int(block[pred]),visits=int(n_visit[pred]),units=int(n_units[pred]),
        tail=float(p[pred]),coverage=coverage,eligible=bool(ok[pred]))

def acquire(split):
    d=pd.read_csv(ROOT/f'{split}_files.csv',dtype={'obsid':str})
    agenda=CAL[CAL.split==split]
    assert sorted(d.obsid)==sorted(agenda.obsid)
    assert d.source.dtype.kind=='i'
    result={}
    lines=[]
    for source,sub in d.groupby('source'):
        counts=[];bits=[];events=0
        for obs in sub[sub.status=='ok'].obsid:
            k=read(obs)
            z,b=histogram(k)
            events+=len(k['t']);counts.append(z);bits.append(b)
            lines.append(dict(source=source,obsid=obs,n=len(k['t']),pairs=z.sum()))
        a,b,c=combine(np.array(counts),np.array(bits))
        result[source]=(a,b,c,dict(scheduled=len(sub),usable=len(counts),events=events))
    pd.DataFrame(lines).to_csv(ROOT/f'{split}_counts.csv',index=False)
    return result

def early():
    rows=acquire('early')
    assert set(rows)==set(STARS.index)
    m=pd.DataFrame([measure(s,*r) for s,r in rows.items()],columns=COLS)
    m.to_csv(ROOT/'early_scores.csv',index=False)
    w=m[m.eligible].copy()
    for c in ['code','hits','block','visits','units','low_us','high_us']:w[c]=w[c].astype(int)
    w.sort_values(['tail','source']).to_csv(ROOT/'forecasts.csv',index=False)
    (ROOT/'lock.json').write_text(json.dumps({f:sha(ROOT/f) for f in LOCK},indent=2)+'\n')
    print(len(w),'of',len(m),'stars with predictions',int(m.events.sum()),int(m.tested_pairs.sum()),flush=True)
    print(w.nsmallest(5,'tail')[['name','hard_first','low_us','hits','visits','units','tail']].to_string(index=False))

def check():
    verify()
    bg=acquire('blank')
    hold=acquire('late')
    assert len(bg)==7 and set(hold)==set(STARS.index)
    total=sum(x[0] for x in hold.values())
    blank=sum(x[0] for x in bg.values())
    back_n,back_p=probability(blank)
    entries=pd.read_csv(ROOT/'forecasts.csv')
    rows=[]
    for x in entries.itertuples():
        r=measure(x.source,*hold[x.source],pred=x.code)
        others=total-hold[x.source][0]
        other_n,other_p=probability(others)
        j=x.code
        veto=back_p[j]<=.05 or other_p[j]<=.05
        r.update(adjusted=min(1.,36*r['tail']),bg_hits=blank[j],bg_block=back_n[j],bg_tail=back_p[j],
           other_hits=others[j],other_block=other_n[j],other_tail=other_p[j],veto=veto,
           passes=r['eligible'] and 36*r['tail']<=.05 and not veto)
        rows.append(r)
    save=pd.DataFrame(rows,columns=COLS+'adjusted bg_hits bg_block bg_tail other_hits other_block other_tail veto passes'.split())
    save.to_csv(ROOT/'validation.csv',index=False)
    print(len(rows),int(save.passes.sum()),'passed')
    print(save.sort_values('tail')[['name','hits','block','visits','units','tail','adjusted','veto']].head().to_string(index=False))
    verify()
if __name__=='__main__':
    late='--late' in sys.argv
    if '--watch' in sys.argv:
        need=['blank','late'] if late else ['early']
        while not all((ROOT/f'{s}_files.csv').exists() for s in need):time.sleep(30)
    if late:check()
    else:early()
