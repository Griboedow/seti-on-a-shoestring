"""Cross the two dates after fixing tracks based on each first visit."""
from select_lines import *

OFFSETS=np.r_[0,np.arange(-999,0),np.arange(1,1000)]*1000
STAGES=['snr','motion','isolated','other_fields','outside_suppression']

def select(x,stage):
    if stage=='snr':return x
    if stage=='motion':return x[x.slope_ok]
    if stage=='isolated':return x[x.slope_ok&x.isolated]
    if stage=='other_fields':return x[x.passes]
    if stage=='outside_suppression':return x[x.passes&x.allowed]
    raise ValueError(stage)

def result(s):
    # The translated frequencies test only the relative match between the two
    # filtered lists. Source-specific selection and all local screens stay fixed.
    groups={}
    cache={}
    controls=[]
    stages=[]
    matches=[]
    for row in s.pairs.itertuples():
        i,j=row.early,row.late
        a,b=s.visits.loc[i],s.visits.loc[j]
        cnt=dict(star=row.star,early=i,late=j)
        for stage in STAGES:
            for k in (i,j):
                if (k,stage) not in cache:
                    src=select(s.hits(k),stage)
                    z=src.sort_values('hz')
                    cache[k,stage]=(z.hz.to_numpy(dtype=float),z.row.to_numpy())
            f,ids=cache[i,stage]
            g,jds=cache[j,stage]
            y=predict(f,a,b)
            lo=np.searchsorted(g,y-15)
            hi=np.searchsorted(g,y+15,side='right')
            cnt[stage]=int((hi-lo).sum())
            if stage=='other_fields':
                for m0 in np.flatnonzero(hi>lo):
                    for n0 in range(lo[m0],hi[m0]):
                        rr,ss=ids[m0],jds[n0]
                        matches.append(dict(star=row.star,early=i,late=j,first=rr,second=ss,
                            first_hz=f[m0],second_hz=g[n0],error_hz=g[n0]-y[m0],
                            first_snr=s.snr[rr],second_snr=s.snr[ss],
                            accepted=bool(outside(f[m0])&outside(g[n0]))))
        stages.append(cnt)
        if row.star not in groups:groups[row.star]=np.zeros((2,len(OFFSETS)),bool)
        if len(f) and len(g):
            for d,proposal in enumerate([predict(f,a,b),predict(f,b,a)]):
                hits=count(g,proposal[:,None]+OFFSETS,15)
                groups[row.star][d] |= hits.any(axis=0)
    tab=pd.DataFrame(stages)
    tab.to_csv(ROOT/'funnel.csv',index=False)
    print('Stage, hit pairs, scan pairs, distinct stars')
    for stage in STAGES:
        print(stage,tab[stage].sum(),(tab[stage]>0).sum(),tab.loc[tab[stage]>0,'star'].nunique())
    cols='star early late first second first_hz second_hz error_hz first_snr second_snr accepted'.split()
    detected=pd.DataFrame(matches,columns=cols)
    detected.to_csv(ROOT/'matches.csv',index=False,float_format='%.12g')
    for d,key in enumerate(['sky','reverse']):
        z=np.array([v[d] for v in groups.values()]).sum(axis=0)
        print(key,'hits',z[0],'nonzero translations',int((z[1:]>0).sum()),'rank',np.mean(z>=z[0]),flush=True)
        for offset,n in zip(OFFSETS,z):
            controls.append(dict(model=key,offset_hz=offset,stars=n))
    pd.DataFrame(controls).to_csv(ROOT/'translations.csv',index=False)
    return detected

def simulated(s):
    rng=np.random.default_rng(625415)
    n=256
    out=[]
    c={}
    def lists(i):
        if i not in c:
            c[i]=(np.sort(s.freq[s.S[i]:s.E[i]]),s.ref_freq(i))
        return c[i]
    for r in s.pairs.itertuples():
        i,j=r.early,r.late
        a,b=s.visits.loc[i],s.visits.loc[j]
        f=rng.uniform(1.101e9,1.757e9,n)
        f[f>=1.199e9]+=.142e9
        # Both endpoints stay 1 MHz away from either edge or the notch.
        g=predict(f,a,b)
        assert np.all((g>1.1e9)&(g<1.9e9)&outside(g))
        x,y=np.rint(f+rng.normal(0,1.5,n)),np.rint(g+rng.normal(0,1.5,n))
        da=f*a.acc/(C+a.v)+rng.normal(0,.008,n)
        db=g*b.acc/(C+b.v)+rng.normal(0,.008,n)
        ok=(abs(y-predict(x,a,b))<=15)&(abs(da-x*a.acc/(C+a.v))<=.020)&(abs(db-y*b.acc/(C+b.v))<=.020)
        early,off1=lists(i)
        late,off2=lists(j)
        isolated=ok&(count(early,x,2000)==0)&(count(late,y,2000)==0)
        success=isolated&(count(off1,x,600)==0)&(count(off2,y,600)==0)
        out.append(dict(star=r.star,early=i,late=j,n=n,motion=ok.sum(),isolated=isolated.sum(),passed=success.sum()))
    tab=pd.DataFrame(out)
    print('injected',tab[['n','motion','isolated','passed']].sum().to_dict())
    tab.to_csv(ROOT/'injected.csv',index=False)

if __name__=='__main__':
    s=Survey()
    found=result(s)
    if len(found):print(found.head(8).to_string(index=False))
    s.cache.clear()
    simulated(s)
