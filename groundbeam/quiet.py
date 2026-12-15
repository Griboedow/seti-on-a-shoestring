"""On another night, would the rules distinguish no flash from the forecast?"""
from distribution import setup,ROOT,STORE,save,np,pd,ground,json,frames
from astropy.coordinates import SkyCoord
from astropy.time import Time

def records(wanted):
    curves={}
    for path in sorted(STORE.glob('dr24-*.json')):
        for key,d in json.loads(path.read_bytes()).items():
            oid=int(key)
            if oid not in wanted:continue
            if oid in curves:assert d['lc']==curves[oid]
            curves[oid]=d['lc']
    assert set(curves)==wanted
    return {oid:pd.DataFrame(d)[['mjd','mag','magerr']].to_numpy() for oid,d in curves.items()}

def measure(values,center):
    t,m,e=values.T
    valid=(abs(t-center)>=2.)&(abs(t-center)<=364.)&np.isfinite(t+m+e)&(e>0)
    # Start an observing night near local noon. Times here are heliocentric MJD.
    order=np.argsort(abs(t-center),kind='stable')
    order=order[valid[order]]
    night=np.floor(t[order]+.2)
    j=order[np.unique(night,return_index=True)[1]]
    if len(j)<21:return np.empty((0,5))
    u=m[j]
    # One measurement excluded from every baseline.
    a=np.broadcast_to(u,(len(j),len(j)))
    other=a[~np.eye(len(j),dtype=bool)].reshape(len(j),-1)
    ref=np.median(other,axis=1)
    x=np.expm1(-ground.SCALE*(u-ref))
    past=np.expm1(-ground.SCALE*(other-ref[:,None]))
    mad=1.4826*np.median(abs(past-np.median(past,axis=1)[:,None]),axis=1)
    quoted=ground.SCALE*(1+x)*e[j]
    s=np.maximum(mad,quoted)
    err=np.hypot(s,1.2533*mad/np.sqrt(len(j)-1))
    return np.column_stack([t[j],x,err,s,np.floor(t[j]+.2)])

def trials(series):
    target=series[0]
    for stamp,x,e,_,night in target:
        ctrl=[]
        for a in series[1:]:
            found=a[(abs(a[:,0]-stamp)*86400<1.)&(a[:,3]<=.03)]
            if len(found)==1:ctrl.append(found[0])
        if len(ctrl)<3:continue
        c=np.array(ctrl)
        z=x-np.median(c[:,1])
        ref=1.2533*max(ground.mad(c[:,1]),np.median(c[:,2]))/np.sqrt(len(c))
        yield dict(hmjd=stamp,n=len(c),excess=z,sigma=np.hypot(e,ref))

def run():
    p=setup()
    d=pd.read_csv(ROOT/'dr24.csv',dtype={'oid':'Int64'}).set_index('node')
    c=pd.read_csv(ROOT/'dr24_controls.csv')
    h=d[d.status=='covered']
    ids={int(i):[int(r.oid)]+c[c.node==i].oid.astype(int).tolist() for i,r in h.iterrows()}
    curves=records({v for a in ids.values() for v in a})
    rows=[]
    for i,oids in ids.items():
        r=p.loc[i]
        t=Time(ground.mjd(r),format='mjd',scale='utc',location=ground.PALOMAR)
        coord=SkyCoord(r.RA,r.Dec,unit='deg')
        center=t.mjd+t.light_travel_time(coord,kind='heliocentric').to_value('day')
        y=list(trials([measure(curves[k],center) for k in oids]))
        z=dict(node=i,TIC=r.TIC,visits=len(y))
        if y:
            q=pd.DataFrame(y)
            z.update(median_sigma=q.sigma.median(),bright=(q.excess>=5*q.sigma).sum())
            for tag in ('expected','hot_model'):
                f=r[tag]
                if not np.isfinite(f): continue
                z[tag+'_power']=((f-abs(q.excess))>=5*q.sigma).mean()
        rows.append(z)
    a=pd.DataFrame(rows)
    save(a,'quiet.csv')
    print(a[['visits','expected_power','hot_model_power']].describe())
    print('total',a.visits.sum())

if __name__=='__main__': run()
