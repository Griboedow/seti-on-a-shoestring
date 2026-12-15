"""Search both reductions at the fixed level, then measure response on the original sampling."""
from retrieve import ROOT,SCR,verify,archive,np,pd,save,time
from dataclasses import dataclass

@dataclass
class Curve:
    sector:int
    crowd:float
    t:np.ndarray
    f:np.ndarray
    cad:np.ndarray

def load(r):
    if r.status!='ok' or not .7<=r.crowd<=1.:return None
    with np.load(archive.lcpath(r.TICID,r.sector),allow_pickle=False) as d:
        assert d['sha256'].item()==r.sha256
        t=d['time']
        f=np.stack([d['pdc'],d['sap']],axis=1)
        good=(d['flag']==0)&np.isfinite(t)&np.isfinite(f).all(axis=1)
        cad=d['cad']
        f[~good]=np.nan
        assert np.all(np.diff(cad)>0)
        if good.sum()<51:return None
    return Curve(r.sector,r.crowd,t,f,cad)

def candidates(s,level):
    # The prefilter uses the lowest of the three test levels.
    med=pd.Series(s.f[:,0]).rolling(51,center=True,min_periods=26).median().to_numpy()
    high=(s.f[:,0]>(1.+.35*level)*med)&(med>0)
    return np.flatnonzero(high[:-3]&high[1:-2]&high[2:-1]&high[3:]),med

def blocks(s,level):
    result=[]
    base=np.array([1.,s.crowd])
    use,med=candidates(s,level/1.5)
    for i in use:
        if s.cad[i+3]-s.cad[i]!=3:continue
        region=slice(max(0,i-18),min(len(s.t),i+22))
        age=s.cad[region]-s.cad[i]
        q=s.f[region]
        good=np.isfinite(q).all(1)
        a,b=q[good&(age>=-17)&(age<=-7)],q[good&(age>=10)&(age<=20)]
        if min(len(a),len(b))<7:continue
        low,high=np.median(a,axis=0),np.median(b,axis=0)
        norm=(low+high)*.5
        if not (norm>0.).all():continue
        step=np.max(abs(high-low)/norm/base)
        if step>.45*level:continue
        v=(s.f[i:i+4]/norm-1.)/base
        result.append(dict(sector=s.sector,cadence=int(s.cad[i]),bjd=s.t[i],
            background=step,pdc=float(np.median(v[:,0])),sap=float(np.median(v[:,1])),
            low=v.min(),high=v.max(),pre=float(np.min(s.f[i:i+4,0]/med[i:i+4]-1.))))
    return result

def verdict(table,level):
    hits=[]
    veto=[]
    for r in table:
        if r['background']>.3*level or r['pre']<.35*level:continue
        if r['low']>1.25*level:veto.append(r)
        if (r['low']>=.85*level and r['high']<=1.15*level and
            max(abs(r[k]/level-1.) for k in ('sap','pdc'))<=.1):hits.append(r)
    times=sorted(r['bjd'] for r in hits)
    repeated=len(times)>1 and times[-1]-times[0]>=1.
    return hits,veto,dict(matches=len(hits),recurrent=repeated,higher=len(veto),passed=repeated and not veto)

def plant(curves,level):
    windows=[]
    for s in curves:
        finite=np.isfinite(s.f).all(1)
        idx=np.flatnonzero((np.convolve(finite.astype(int),np.ones(61,dtype=int),'valid')==61)&
                           ((s.cad[60:]-s.cad[:-60])==60))+30 if len(finite)>=61 else []
        if len(idx):windows.extend((s.t[i],s,i) for i in idx)
    if len(windows)<2:return []
    first,last=windows[0][0],windows[-1][0]
    if last-first<1.1:return []
    a=windows[len(windows)//4]
    b=windows[(len(windows)*3)//4]
    if b[0]-a[0]<1.05:a,b=windows[0],windows[-1]
    result=[]
    for (_,s,i),width in zip((a,b),(4,8)):
        norm=np.median(s.f[i-25:i+25],axis=0)
        u=slice(i-1,i+width+1)
        s.f[u]+=np.r_[.5,np.ones(width),.5][:,None]*norm*level*[1.,s.crowd]
        result.append((s.sector,int(s.cad[i]),width))
    return result

def process(star,curves):
    level=star.level
    row=dict(tic=star.tic,primary=star.primary,level=level,files=len(curves),
             points=sum(int(np.isfinite(s.f[:,0]).sum()) for s in curves))
    records=[]
    raw=[r for s in curves for r in blocks(s,level)]
    for tag,scale in [('low_',1./1.5),('',1.),('high_',1.5)]:
        hits,veto,stats=verdict(raw,level*scale)
        row.update({tag+k:v for k,v in stats.items()})
        if not tag:
            for name,group in [('match',hits),('higher',veto)]:
                records.extend(dict(tic=star.tic,kind=name,**x) for x in group)
    added=plant(curves,level)
    found=False
    accepted=False
    if added:
        fake=[r for s in curves for r in blocks(s,level)]
        matches,excess,stats=verdict(fake,level)
        found=all(any(r['sector']==sec and cad<=r['cadence']<=cad+n-4 for r in matches)
                  for sec,cad,n in added)
        accepted=found and stats['passed']
    row.update(injected=bool(added),located=found,recovered=accepted)
    return row,records

def run():
    verify()
    files=pd.read_csv(ROOT/'files.csv')
    d=pd.read_csv(ROOT/'levels.csv')
    rows=[]
    records=[]
    for r in d.itertuples():
        curves=[load(s) for s in files[files.TICID==r.tic].sort_values('sector').itertuples()]
        result,samples=process(r,[s for s in curves if s is not None])
        rows.append(result)
        records.extend(samples)
        if len(rows)%50==0:print(len(rows),flush=True)
    table=pd.DataFrame(rows)
    save(table,'results.csv')
    save(pd.DataFrame(records,columns=['tic','kind','sector','cadence','bjd','background','pdc','sap','low','high','pre']),'blocks.csv')
    print(table.groupby('primary')[['files','points','recurrent','passed','low_passed','high_passed',
                                      'injected','located','recovered']].sum().to_string())
    print('With data, any match, any higher',int((table.files>0).sum()),int((table.matches>0).sum()),
            int((table.higher>0).sum()))
    verify()

if __name__=='__main__':run()
