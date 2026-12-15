"""Compare red optical modulation with the 2010 WISE phase, allowing for tides."""
from acquire import *
from astropy.time import Time
from scipy.linalg import lstsq
P=.30992678
T0=2458357.72859
PH=.95
AMP=.057
MAG=np.log(10)/2.5
COL='bjd mag err exposure zero fwhm ellipticity airmass x y angle sky peak segment version trigger flags cm corrected'.split()
def read():
    tables=[]
    for k in SOURCES:
        p=SCR/(k+'.txt')
        assert '06052936+6049231' in p.read_text()[:2500]
        q=pd.DataFrame(np.loadtxt(p),columns=COL)
        q['series']=k;q['row']=np.arange(len(q))
        q['night']=np.floor(q.bjd-.25).astype(int)
        q['group']=pd.factorize(list_of_ids(q))[0]
        q['phase']=((q.bjd-T0)/P)%1
        q['year']=np.floor(Time(q.bjd.to_numpy(),format='jd',scale='tdb').jyear).astype(int)
        q['valid']=(q.err>0)&(q.err<.1)&(q['flags']==0)&(q.trigger==0)&(q.mag.abs()<1)&(q.corrected.abs()<1)
        tables.append(q)
    return pd.concat(tables,ignore_index=True)
def list_of_ids(q):
    return pd.MultiIndex.from_arrays([q.night,q.segment,q.version,np.cos(np.radians(q.angle))<0])
def demean(y,j,w):
    if y.ndim==2:return np.column_stack([demean(x,j,w) for x in y.T])
    sw=np.bincount(j,weights=w)
    return y-(np.bincount(j,weights=y*w)/sw)[j]
def solve(g,kind='raw',phase=PH,inject=0,free=False):
    a=2*np.pi*(g.phase.to_numpy()-phase)
    f=np.cos(a)
    y=-MAG*(g.corrected if kind=='corrected' else g.mag).to_numpy()+np.log1p(inject*f)
    w0=1/np.maximum(MAG*g.err.to_numpy(),.002)**2
    w=w0.copy()
    j=pd.factorize(g.group)[0]
    n=pd.factorize(g.night)[0]
    cols=[f,np.cos(2*a),np.sin(2*a)]
    if free:cols.append(np.sin(a))
    if kind=='weather':cols.extend([g.airmass.to_numpy(),g.cm.to_numpy(),g.fwhm.to_numpy()])
    X=np.column_stack(cols)
    for it in range(7 if kind=='robust' else 1):
        m=demean(X,j,w)
        target=demean(y,j,w)
        coef,_,rank,_=lstsq(m*np.sqrt(w[:,None]),target*np.sqrt(w))
        if rank<len(cols):return None
        rem=target-m@coef
        if it<6 and kind=='robust':
            z=rem*np.sqrt(w0)
            threshold=max(3,3*1.4826*np.median(abs(z-np.median(z))))
            w=w0*threshold/np.maximum(threshold,abs(z))
    v=m[:,0]-m[:,1:]@lstsq(m[:,1:]*np.sqrt(w[:,None]),m[:,0]*np.sqrt(w))[0]
    den=np.dot(w,v*v)
    support=den/np.dot(w,f*f)
    leverage=w*v*v/den
    influence=np.bincount(n,weights=w*v*rem)/den
    share=np.bincount(n,weights=leverage)
    nights=int((share>1.e-4).sum())
    df=len(g)-len(np.unique(j))-rank
    se=np.sqrt(np.sum(influence**2)*nights/max(nights-1,1)*(len(g)-1)/max(1,df))
    result=dict(n=len(g),nights=g.night.nunique(),supported_nights=nights,groups=len(np.unique(j)),df=df,
        support=support,max_point=leverage.max(),max_night=share.max(),amplitude=coef[0],cluster_se=se,
        double_wave=np.hypot(*coef[1:3]),free_amplitude=np.hypot(coef[0],coef[3]) if free else np.nan,
        free_peak=(phase+np.arctan2(coef[3],coef[0])/2/np.pi)%1 if free else np.nan,
        usable=nights>=4 and support>=.1)
    raw=g[['series','row','bjd','night','phase']].copy()
    raw['partial_logflux']=rem+v*coef[0];raw['partial_template']=v
    raw['residual']=rem;raw['weight']=w;raw['leverage']=leverage
    return result,raw

def windows(q):
    w=pd.read_csv(ROOT.parent/'phase'/'wise.csv')
    w=w[(w.source=='LHS1817')&(w.band==2)]
    for run,label in [('four','March'),('three','September')]:
        u=w[w.run==run]
        lo,hi=u.bjd.min(),u.bjd.max();mid=(lo+hi)/2
        for radius in (90,30):
            g=q[(q.series=='early')&((q.bjd-mid).abs()<=radius)]
            yield label+'_'+str(radius),g,lo,hi
    for (name,year),g in q.groupby(['series','year']):
        yield f'{name}_{year}',g,np.nan,np.nan

def main():
    q=read()
    rows=[];parts=[];nights=[];out=[]
    for label,x,lo,hi in windows(q):
        g=x[x.valid].copy()
        d=dict(window=label,total=len(x),valid=len(g),night_count=g.night.nunique(),wise_first=lo,wise_last=hi)
        if not len(g):
            rows.append(d);continue
        d.update(first=g.bjd.min(),last=g.bjd.max(),overlap=g.bjd.between(lo,hi).sum() if np.isfinite(lo) else None)
        if np.isfinite(lo):
            d.update(nearest_days=float(np.maximum(0,np.maximum(lo-g.bjd,g.bjd-hi)).min()))
        rows.append(d)
        if g.night.nunique()<2 or len(g)<10:continue
        for kind in ['raw','corrected','robust','weather']:
            res=solve(g,kind)
            if res is None:continue
            val,partial=res
            regen=solve(g,kind,inject=AMP)[0]
            full=solve(g,kind,free=True)
            drops=[]
            for night in g.night.unique():
                sub=g[g.night!=night]
                value=solve(sub,kind)
                if value:drops.append(value[0]['amplitude'])
            phasegrid=[solve(g,kind,t)[0]['amplitude'] for t in [.90,.92,.95,.98,1.]]
            val.update(window=label,method=kind,response=regen['amplitude']-val['amplitude'],
                drop_min=min(drops,default=np.nan),drop_max=max(drops,default=np.nan),
                phase_min=min(phasegrid),phase_max=max(phasegrid))
            if full:val.update({k:full[0][k] for k in ['free_amplitude','free_peak']})
            out.append(val)
            if kind=='raw' and label.endswith('_90'):
                partial['window']=label;parts.append(partial)
                for night,v in partial.groupby('night'):
                    power=(v.weight*v.partial_template**2).sum()
                    f=(v.weight*v.partial_template*v.partial_logflux).sum()
                    nights.append(dict(window=label,night=night,n=len(v),start=v.bjd.min(),stop=v.bjd.max(),
                        span_hr=24*(v.bjd.max()-v.bjd.min()),weight_share=v.leverage.sum(),
                        contribution=(f/power)*v.leverage.sum() if power>0 else 0.))
    for name,table in [('coverage',pd.DataFrame(rows)),('test',pd.DataFrame(out)),
               ('points',pd.concat(parts)),('nights',pd.DataFrame(nights))]:
        table.to_csv(ROOT/(name+'.csv'),index=False,float_format='%.13g')
    print(pd.DataFrame(rows).head(4).round(3).to_string(index=False))
    result=pd.DataFrame(out)
    print(result[(result.method=='raw')|result.window.str.endswith('_90')][
        ['window','method','n','supported_nights','support','max_night','amplitude','cluster_se',
         'drop_min','drop_max','response','free_amplitude','free_peak']].round(5).to_string(index=False))
if __name__=='__main__':main()
