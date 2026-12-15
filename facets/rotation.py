"""Inspect the selected TOI-2322 b phase using a local baseline and a rotation model."""
from survey import *
TIC=300812741
FIELDS=['pdc','sap']
ROT=21.28
J=240

def wave(t,zero):
    phi=2*np.pi*(t-zero)/ROT
    return np.column_stack([np.ones_like(t)]+[f(phi*i) for i in [1,2] for f in [np.sin,np.cos]])

def subtract(g,frame):
    # Estimate the out-of-window wave separately in the two light curves.
    t,cad,ok,d,crowd=frame
    keep=ok&(abs(wrap(g.phase(t)-ANGLES[J]))*g.period>g.duration)
    flux=np.column_stack([d[f][keep] for f in FIELDS])
    binned=pd.DataFrame(dict(t=t[keep],pdc=flux[:,0],sap=flux[:,1])).groupby(np.floor(8*t[keep])).median()
    coeff=np.linalg.lstsq(wave(binned.t.to_numpy(),g.t0),binned[FIELDS].to_numpy(),rcond=None)[0]
    new=d.copy()
    waves=wave(t,g.t0)[:,1:]@coeff[1:]
    metadata={}
    for i,f in enumerate(FIELDS):
        new[f]=d[f].astype(float)-waves[:,i]
        metadata[f+'_rot']=1.e6*np.linalg.norm(coeff[1:3,i])/coeff[0,i]
        metadata[f+'_harm']=1.e6*np.linalg.norm(coeff[3:,i])/coeff[0,i]
    return (t,cad,ok,new,crowd),metadata

def local(g,frame,sector,split):
    t,cad,ok,d,crowd=frame
    delta=(t-g.t0)/g.period-ANGLES[J]
    e=np.rint(delta)
    x=(delta-e)*g.period/g.duration
    pulse=g.predict(t,J)
    use=ok&(abs(x)<=2.)
    events=[];profiles=[]
    for epoch in np.unique(e[use]):
        k=use&(e==epoch)
        u=x[k]
        h=pulse[k]
        counts=[sum(h>0),sum(u<-.5),sum(u>.5)]
        if min(counts)<40:continue
        centre=g.t0+(epoch+ANGLES[J])*g.period
        row=dict(split=split,sector=sector,orbit=int(epoch),bjd=2457000+centre,
                 rotation=((centre-g.t0)/ROT)%1,parity=int(epoch)%2,n=counts[0],
                 before=counts[1],after=counts[2])
        curves={}
        for f in COLS:
            y=d[f][k].astype(float)
            okf=np.isfinite(y)
            if okf.sum()<.8*len(y):continue
            if f in FIELDS:y=(y/np.nanmedian(y)-1.)*1.e6
            else:y=y-np.nanmedian(y)
            X=np.column_stack([np.ones_like(u),u,u*u,h])
            for degree,tag in [(1,'line'),(2,'quad')]:
                z=X[:,list(range(degree+1))+[3]]
                inv=np.linalg.pinv(z[okf])
                pars=inv@y[okf]
                row[f+'_'+tag]=pars[-1]
                if f in FIELDS:
                    new=inv@(y[okf]+226.6*h[okf]*(1 if f=='pdc' else crowd))
                    row[f+'_'+tag+'_gain']=new[-1]-pars[-1]
                if degree==1:curves[f]=y-z[:,:-1]@pars[:-1]
        for j in range(24):
            inside=(u>=-2+j/6)&(u< -2+(j+1)/6)
            if not inside.any():continue
            profiles.append(dict(split=split,sector=sector,orbit=int(epoch),bin=j,
                            hours=(-2.+(j+.5)/6)*g.duration*24,template=h[inside].mean(),
                            **{f:np.nanmean(y[inside]) for f,y in curves.items()}))
        events.append(row)
    return events,profiles

def main():
    verify()
    g=Geometry(CAT[CAT.pl_name=='TOI-2322 b'].iloc[0])
    rows=[];events=[];profiles=[]
    for split in ['early','late']:
        pre=pd.read_csv(ROOT/f'{split}_sectors.csv')
        stars=pre[pre.tic==TIC].copy()
        for r in stars.itertuples():
            frame=raw(TIC,r.sector)
            filt,info=subtract(g,frame)
            fits,_=evaluate(g,filt,FIELDS)
            check=evaluate(g,frame,FIELDS)[0][J]
            assert np.allclose(check,[r.amplitude,r.aperture],equal_nan=True)
            rows.append(dict(split=split,sector=r.sector,pdc=r.amplitude,sap=r.aperture,
                             pdc_after=fits[J,0],sap_after=fits[J,1],**info))
            a,b=local(g,frame,r.sector,split)
            events.extend(a);profiles.extend(b)
    d=pd.DataFrame(rows)
    e=pd.DataFrame(events)
    assert e.orbit.is_unique
    save(d,'rotation.csv');save(e,'events.csv')
    pr=pd.DataFrame(profiles).groupby(['split','bin']).agg(
        n=('orbit','size'),hours=('hours','mean'),template=('template','mean'),
        **{v:(v,'mean') for v in COLS},scatter=('pdc','std')).reset_index()
    save(pr,'profile.csv')
    summary=[]
    for s,b in e.groupby('split',sort=False):
        for label,sample in [('all',b),('even',b[b.parity==0]),('odd',b[b.parity==1])]:
            for f in [v for v in e.columns if v.endswith(('_line','_quad'))]:
                y=sample[f].dropna()
                summary.append(dict(split=s,sample=label,field=f,n=len(y),positive=sum(y>0),
                   median=y.median(),mean=y.mean(),sem=y.sem(),gain=sample[f+'_gain'].mean() if f+'_gain' in sample else np.nan))
    out=pd.DataFrame(summary)
    save(out,'event_summary.csv')
    print(d.groupby('split').median().round(3).to_string())
    print(out[out.field.isin(['pdc_line','pdc_quad','sap_line','sap_quad'])].round(2).to_string(index=False))
if __name__=='__main__':main()
