"""Find encounters in the plane normal to each star. Do not load later fluxes."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import json
from events import events
from timecheck import np,pd,C,ROOT,SCR,orbit,observer,dot,sky

YEAR=365.256363004

def project(v,n):
    return v-n*dot(v,n)[...,None]

def speed(o,t,n):
    v=o(t,1)
    return np.linalg.norm(project(v,n),axis=-1)/(1.+dot(v,n)/C)

def save(d,k):
    d.to_csv(ROOT/k,index=False,lineterminator='\n',float_format='%.15g')

def roots(o,src,n,grid):
    """Bracket negative-to-positive zeros of the derivative of squared distance."""
    p=o(grid)
    v=o(grid,1)
    grad=dot(p,v)[None,:]-src@v.T-(n@p.T-dot(src,n)[:,None])*(n@v.T)
    i,j=np.where((grad[:,:-1]<0)&(grad[:,1:]>=0))
    if not len(i):return i,np.array([])
    lo=grid[j]
    hi=grid[j+1]
    normal=n[i]
    anchor=src[i]
    for _ in range(27):
        t=.5*(lo+hi)
        earlier=dot(project(o(t)-anchor,normal),o(t,1))<0
        lo=np.where(earlier,t,lo)
        hi=np.where(earlier,hi,t)
    return i,.5*(lo+hi)

def geometry(o,d,start,end,minutes):
    n=sky(d.RA.to_numpy(),d.Dec.to_numpy())
    peak=d.peak_time.to_numpy()
    a=observer(o,peak,n)
    src=o(a)
    size=speed(o,a,n)*d.timescale.to_numpy()/1440.
    grid=np.linspace(start,end,1+max(2,int(np.ceil((end-start)*1440./minutes))))
    i,t=roots(o,src,n,grid)
    if not len(i):return None
    n=n[i]
    miss=np.linalg.norm(project(o(t)-src[i],n),axis=-1)/size[i]
    bjd=t+dot(o(t),n)/C
    ok=(miss<=.5)&(bjd-peak[i]>=300.)
    if not ok.any():return None
    i,t,n,miss,bjd=i[ok],t[ok],n[ok],miss[ok],bjd[ok]
    q=d.iloc[i].copy()
    width=1440.*size[i]/speed(o,t,n)
    delay=bjd-peak[i]
    q['diameter_au']=size[i]
    q['miss']=miss
    q['bjd']=bjd
    q['minutes']=width
    q['height']=q.amplitude.to_numpy()*2.**(-4.*miss**2)
    q['annual_offset_minutes']=1440.*(delay-YEAR*np.rint(delay/YEAR))
    q['distinct']=abs(q.annual_offset_minutes)>=3.*width
    return q

def forecast(minutes=60):
    o=orbit()
    a=pd.read_csv(events()).rename(columns={'TIC':'tic','sector':'trigger_sector'})
    a=a[['tic','trigger_sector','peak_time','timescale','amplitude']]
    assert a.amplitude.min()>0 and not a.duplicated(['tic','peak_time']).any()
    assert a.trigger_sector.max()==69
    v=pd.read_csv(ROOT/'visits.csv.gz')
    assert v.sector.between(70,106).all()
    assert not v.duplicated(['tic','sector','start']).any()
    stats={'events':len(a),'stars':a.tic.nunique()}
    a=a[a.timescale.between(6,180)]
    stats.update(width_events=len(a),width_stars=a.tic.nunique())
    a=a[a.tic.isin(v.tic)]
    stats.update(scheduled_events=len(a),scheduled_stars=a.tic.nunique())
    a=a.set_index('tic')
    rows=[]
    for (start,end),g in v.groupby(['start','end']):
        d=g.join(a,on='tic',how='inner')
        d=d[d.peak_time<end-299.99]
        for j in range(0,len(d),1000):
            q=geometry(o,d.iloc[j:j+1000],start,end,minutes)
            if q is not None:rows.append(q)
    res=pd.concat(rows,ignore_index=True).sort_values(['miss','height','tic','peak_time','bjd'],
                                                  ascending=[True,False,True,True,True])
    stats.update(crossings=len(res),crossing_stars=res.tic.nunique())
    keep=res[res.distinct].copy()
    stats.update(distinct=len(keep),distinct_stars=keep.tic.nunique())
    best=keep.drop_duplicates('tic').head(512)
    stats['chosen']=len(best)
    return res,best,stats

def run():
    assert (ROOT/'timecheck.csv').exists()
    assert pd.read_csv(ROOT/'timecheck.csv').worst_seconds.max()<2.
    rows,chosen,counts=forecast()
    print(counts,flush=True)
    more,other,counts2=forecast(30)
    assert counts==counts2
    for a,b in [(rows,more),(chosen,other)]:
        keys=['tic','sector','peak_time']
        assert np.array_equal(a[keys].to_numpy(),b[keys].to_numpy())
        np.testing.assert_allclose(a.bjd,b.bjd,rtol=0.,atol=2.e-8)
    save(rows,'crossings.csv')
    save(chosen,'predictions.csv')
    (ROOT/'counts.json').write_text(json.dumps(counts,indent=2)+'\n')
    print(chosen[['tic','sector','miss','height','minutes','annual_offset_minutes']].head())
if __name__=='__main__':run()
