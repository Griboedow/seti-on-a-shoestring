"""Can ordinary negative transits create the observed positive phase score?"""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
FAC=ROOT.parent/'facets'
sys.path.insert(0,str(FAC))
import model as m
from model import np,pd
import survey
from scipy.stats import spearmanr
TIC=364186197
SECOND=300812741
P,T0=4.424703,1740.8584
J=347
DEPTH=2447.
WIDTH=1.65
INJ=172.12
FIELDS=['pdc','sap']

def export(rows,name):
    pd.DataFrame(rows).to_csv(ROOT/name,index=False,float_format='%.12g')

def shift(t):
    return m.wrap((t-T0)/P)*P*24

def negative(t):
    return -DEPTH*np.maximum(0.,1.-abs(shift(t))/(WIDTH/2.))

def masks(t,ok,mean=False):
    for p in m.MASK[m.MASK.tic==TIC].itertuples():
        if mean and p.pl_name=='TOI-1408 b':
            ph=(t-T0)/P
            ok=ok&(abs(m.wrap(ph))*P*24>1.4)&(abs(m.wrap(ph+.5))*P>m.clear(p))
        else:
            ph=(t-(p.pl_tranmid-2457000.))/p.pl_orbper
            ok=ok&(abs((ph+.25)%.5-.25)*p.pl_orbper>m.clear(p))
    return ok

def plain(tic,sector):
    with np.load(m.SCR/f'lc_{int(tic)}_{int(sector)}.npz') as f:
        t=f['time'];ok=np.isfinite(t)&(f['flag']==0)&np.isfinite(f['pdc'])&np.isfinite(f['sap'])
        return t,f['cad'],ok,{c:f[c] for c in m.COLS},float(f['crowd'])

def subset(frame,kind):
    t,cad,ok,d,crowd=frame
    valid=masks(t,ok,kind=='mean')
    if kind=='added':valid&=abs(shift(t))>1.4
    return t,cad,valid,d,crowd

def direct(g,t,ok,flux):
    k=np.minimum(m.N-1,(g.phase(t[ok])*m.N).astype(int))
    n=np.bincount(k,minlength=m.N)
    y=np.bincount(k,weights=flux[ok],minlength=m.N)
    fitted=g.solve(n,y[:,None])[0][:,0]
    # Remove just a weighted constant, without higher harmonics.
    col=g.h[np.where(g.index==J)[0][0]].toarray().ravel()
    avg=col@n/n.sum()
    coef=(col-avg)@y/(((col-avg)**2)@n)
    return fitted,coef

def actual_noharm(g,frame):
    t,cad,ok,d,crowd=frame
    x=(d['pdc']/np.median(d['pdc'][ok])-1)*1.e6
    v=m.trend(x,cad,ok,max(1.,5*g.duration))
    return direct(g,t,ok&np.isfinite(v),v)

def clocks():
    row=m.CAT[m.CAT.pl_name=='TOI-1408 b'].iloc[0].copy()
    old=m.Geometry(row)
    row=row.copy()
    row.pl_orbper=P;row.pl_tranmid=T0+2457000
    return old,m.Geometry(row)

def peaks(g,frame,sector):
    t,cad,ok,d,crowd=frame
    q=np.rint((t-T0)/P)
    x=shift(t)
    h=m.wrap(g.phase(t)-m.ANGLES[J])*g.period*24
    rows=[]
    for orbit in np.unique(q[ok]):
        k=ok&(q==orbit)&(abs(x)<4.)
        base=k&(abs(x)>1.5)
        use=k&(abs(x)<=1.5)
        if min(sum(base&(x<0)),sum(base&(x>0)))<25 or sum(use)<60:continue
        rel=x[use]
        test=np.arange(-90.,91.,1.)/60.
        shape=np.maximum(0.,1.-abs(rel[None,:]-test[:,None])/(WIDTH/2.))
        info=dict(sector=sector,orbit=int(orbit),predicted_bjd=2457000+T0+orbit*P,
                  hours_late=24*(g.t0-T0+orbit*(g.period-P)),n=use.sum())
        for field in m.COLS:
            y=d[field].astype(float)
            z=base&np.isfinite(y)
            if z.sum()<50 or not np.isfinite(y[use]).all():continue
            if field in FIELDS:y=(y/np.median(y[z])-1)*1.e6
            val=y[use]-np.polyval(np.polyfit(x[z],y[z],1),rel)
            norm=(shape**2).sum(axis=1)
            dots=shape@val
            if field=='pdc':
                chi=np.minimum(dots,0.)**2/np.maximum(norm,1)
                best=np.argmax(chi)
                info['offset_minutes']=60*test[best]
            info[field+'_depth']=-dots[best]/max(1.,norm[best])
        rows.append(info)
    return rows

def summary(g,a,label,rows):
    z,n,sc,pos,med=m.scale_rows(a[:,:,0])
    rank=m.test_rank(z,J,TIC)
    sap=m.scale_rows(a[:,:,1])[4][J]
    passed=n[J]>=3 and 3*pos[J]>=2*n[J] and med[J]>0 and sap>0 and sc[J]>0 and rank<=.05/12
    rows.append(dict(model=label,n=n[J],positive=pos[J],median_ppm=med[J],sap_ppm=sap,
                score=sc[J],rank=rank,adjusted=min(1.,12*rank) if np.isfinite(rank) else np.nan,passes=passed))

def primary():
    survey.verify()
    old,mean=clocks()
    metrics=[];results=[];events=[];profiles=[]
    for split in ['early','late']:
        pre=pd.read_csv(FAC/f'{split}_sectors.csv').query('tic==@TIC')
        stored={}
        for r in pre.itertuples():
            raw=plain(TIC,r.sector)
            t,cad,ok,d,crowd=subset(raw,'original')
            sim,constant=direct(old,t,ok,negative(t))
            actual,rawonly=actual_noharm(old,(t,cad,ok,d,crowd))
            assert np.isclose(r.amplitude,actual[J],rtol=1.e-6)
            info=dict(split=split,sector=r.sector,shift_hours=np.nanmedian(np.rint((t-T0)/P))*(old.period-P)*24+24*(old.t0-T0),
                    observed=r.amplitude,noharm=rawonly,prediction=sim[J],noharm_prediction=constant,
                    correlation=spearmanr(sim,actual,nan_policy='omit').statistic,
                    leaked=np.sum((negative(t)<0)&ok),total=np.sum((negative(t)<0)&raw[2]))
            for variant,g in [('original',old),('added',old),('mean',mean)]:
                frame=subset(raw,variant)
                for size in [0.,INJ]:
                    label=variant+('_injected' if size else '')
                    a,_=m.evaluate(g,frame,FIELDS,(J,size) if size else None)
                    stored.setdefault(label,[]).append(a)
                    info[label]=a[J,0]
                    if variant=='original' and size==0:assert np.isclose(a[J,0],r.amplitude)
            for k in old.index:
                profiles.append(dict(split=split,sector=r.sector,j=k,phase=m.ANGLES[k],measured=actual[k],
                               expected=sim[k],cleaned=stored['added'][-1][k,0]))
            metrics.append(info);events+=peaks(old,raw,r.sector)
        for label,a in stored.items():
            summary(mean if label.startswith('mean') else old,np.array(a),split+'_'+label,results)
    d=pd.DataFrame(metrics)
    export(d,'sectors.csv');export(results,'tests.csv');export(events,'midpoints.csv');export(profiles,'phase.csv')
    print(d[['sector','shift_hours','observed','prediction','noharm','added','mean']].round(1).to_string(index=False))
    rho=spearmanr(d.observed,d.prediction).statistic
    print('rho',rho,'late prediction',d.prediction.iloc[-9:].median())
    print(pd.DataFrame(results).round(5).tail(6).to_string(index=False))
    survey.verify()

def nearby():
    old,mean=clocks()
    files=pd.read_csv(ROOT/'extra_files.csv').query("status=='ok'")
    controls=[];extra=[];by_star=[]
    late=pd.read_csv(FAC/'late_sectors.csv').query('tic==@TIC')
    second=m.Geometry(m.CAT[m.CAT.pl_name=='TOI-2322 b'].iloc[0])
    for tic,part in files.groupby('TICID'):
        tested={}
        for sec in part.sector:
            if tic==SECOND:
                frame=m.raw(tic,sec)
                for power in [0.,226.6]:
                    a,_=m.evaluate(second,frame,FIELDS,(240,power))
                    extra.append(dict(tic=tic,sector=sec,ppm=power,estimated=a[240,0],aperture=a[240,1],
                            z=m.scale_rows(a[None,:,0])[0][0,240]))
                continue
            raw=plain(tic,sec)
            rec=dict(tic=tic,sector=sec,late=sec in late.sector.values)
            for variant in ['original','added']:
                t,cad,ok,d,crowd=subset(raw,variant)
                for mode in ['quiet','dip']:
                    data=d.copy()
                    if mode=='dip':
                        for f in FIELDS:
                            data[f]=d[f].astype(float)+np.median(d[f][ok])*negative(t)*1.e-6*(1 if f=='pdc' else crowd)
                    a,_=m.evaluate(old,(t,cad,ok,data,crowd),FIELDS)
                    tag=variant+'_'+mode
                    rec[tag]=a[J,0]
                    if rec['late']:tested.setdefault(tag,[]).append(a)
            rec['difference']=rec['original_dip']-rec['original_quiet']
            assert np.isclose(rec['added_dip'],rec['added_quiet'],equal_nan=True)
            controls.append(rec)
        for tag,arr in tested.items():
            summary(old,np.array(arr),tag,by_star)
            by_star[-1]['tic']=tic
    export(controls,'controls.csv');export(extra,'second.csv');export(by_star,'control_tests.csv')
    print(pd.DataFrame(by_star).groupby('model').agg({'n':'sum','passes':'sum','median_ppm':'median'}))
    print(pd.DataFrame(extra).round(2).to_string(index=False))
if __name__=='__main__':
    primary()
    nearby()
