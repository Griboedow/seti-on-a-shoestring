"""Apply HD 139139's wing calibration on other, variably sized stamps."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'halo'))
import train as tr
from train import np,pd,m,fits,maximum_filter1d,polynomial
from fetch import cases,SCR,ROOT
from datetime import datetime,timezone

def general(W,Z,peak,row0):
    # Same five model families as train.features, allowing a different stamp size.
    shape = W/W.sum(axis=(1,2))[:,None,None]
    pix = shape.reshape(len(W),-1)
    col = shape.sum(axis=1)
    row = shape.sum(axis=2)
    L = col[:,:peak].sum(axis=1)
    R = col[:,peak:].sum(axis=1)
    wt = np.arange(W.shape[1],dtype=float)-row0
    cy = row@wt
    basic = np.column_stack((L-.35, cy-.3))
    richer = np.column_stack((basic,(row@(wt**2)-cy**2)-1.0,
                    col[:,peak-2]+col[:,peak+1]-.1,
                    (shape[:,:,:peak].sum(axis=2)@wt)/L-(shape[:,:,peak:].sum(axis=2)@wt)/R))
    c = np.column_stack((pix,row,col))
    return {'external':polynomial(Z,4),
            'moments':np.column_stack((polynomial(basic,6),polynomial(Z,3),c)),
            'shape':np.column_stack((polynomial(richer,4),polynomial(Z,3),c)),
            'wing_only':np.column_stack((polynomial(richer,4),c)),
            'coupled':np.column_stack((polynomial(np.column_stack((richer,Z)),3),polynomial(basic,6,4),c))}

def apply(t,h,good,X,T,W,off,folds,Z,peak,row0,verify=False):
    idx=np.flatnonzero(good)
    old=tr.features
    tr.features=lambda w,z:general(w,z,peak,row0)
    try:
        table,models=tr.predict(W[good],Z[good],T[good],folds,idx,folds[good],off[good])
    finally:
        tr.features=old
    best=table[table.family!='external'].iloc[0]
    unit=np.median(T[good])
    y=T/unit
    u=np.full(len(t),np.nan)
    u[good]=W[good].sum(axis=(1,2))/np.exp(models[best.model])/unit
    if verify:
        stored=np.load(tr.SCR/'series.npz')
        assert best.model=='coupled_0.0001'
        assert np.allclose(stored['U'][good],u[good],rtol=0,atol=2.e-10)
    Q=m.orth(X)
    keep=m.trim(y[good],Q)&m.trim(u[good],Q)
    I=idx[keep]
    Q=m.orth(X[keep])
    data=np.column_stack((-y[I],-u[I]))
    E=data-Q@(Q.T@data)
    a=np.zeros((len(t),3+Q.shape[1]))
    a[I,0:2]=E
    a[I,2:-1]=Q
    a[I,-1]=1.
    b=m.shifts(a[:,:-1],h)
    power=m.shifts(a[:,[-1]],h*h).ravel()
    length=np.sqrt(np.maximum(0,power-(b[:,2:]**2).sum(axis=1)))
    ok=(power>=power[0]*.5)&(length>1.e-10)
    assert ok[0] and ok.sum()>=100
    score=b[ok,:2]/length[ok,None]
    tab=score/length[0]
    dt,ut=tab.T
    z=dt-ut
    # Conditional on the original common mask, a whole-image dimming leaves the
    # normalized shape invariant and adds the projected fractional signal.
    inds=np.flatnonzero(ok)[1:]
    shifts=inds[np.linspace(0,len(inds)-1,256).astype(int)]
    H=h[(I[:,None]-shifts[None,:])%len(t)]
    G=H-Q@(Q.T@H)
    test=(G*(E[:,[1]]+u[I,None]*H*dt[0])).sum(axis=0)/np.linalg.norm(G,axis=0)
    threshold=np.sort(score[:,1])[-int(.01*len(score))]
    if verify:
        assert np.allclose([dt[0],ut[0]],[.8805024436,.08968639559],atol=2.e-6)
    return dict(model=best.model,calibration_ppm=best.mad_ppm,n=len(I),overlap=int((h[I]>0).sum()),
            direct=dt[0],inferred=ut[0],ratio=ut[0]/dt[0],direct_n=m.mad(dt),inferred_n=m.mad(ut),
            difference_n=m.mad(z),difference_rank=(z>=z[0]).mean(),wing_rank=(ut>=ut[0]).mean(),
            direct_rank=(dt>=dt[0]).mean(),eligible_shifts=len(dt),injection_hits=int((test>=threshold).sum()),
            reliable=((h[I]>0).sum()>=12 and dt[0]>4*m.mad(dt) and dt[0]>3*m.mad(z)))

def box(row,t,dt):
    centre=row.pl_tranmid-2454833
    P=row.pl_orbper
    half=row.pl_trandur/48
    x=(t-centre+P/2)%P-P/2
    return row.depth*np.maximum(0,np.minimum(x+dt/2,half)-np.maximum(x-dt/2,-half))/dt

def run(row,df):
    with fits.open(SCR/row.file) as f:
        d=f[1].data
        a={k:d[k].astype(float) for k in ('TIME','POS_CORR1','POS_CORR2','QUALITY','CADENCENO')}
        P=np.nan_to_num(d['FLUX'].astype(float))
        dt=f[1].header['TIMEDEL']
        chan=f[0].header['CHANNEL']
    T=P.sum(axis=(1,2))
    a.update(direct=T,virtual=np.zeros(len(T)),masked=np.zeros(len(T)),dt=dt)
    # This shared helper only provides the clock and nuisance matrix here.
    t,_,good,X=m.design(a)
    h=box(row,t,dt)
    covered=h.copy()
    for other in df[(df.file==row.file)&(df.pl_name!=row.pl_name)].itertuples():
        b=box(other,t,dt)
        X=X[b[good]==0]
        good &= b==0
        covered+=b
    col=np.median(P[good].sum(axis=1),axis=0)
    peak=col.argmax()
    row0=round(np.median(P[good].sum(axis=2)@np.arange(P.shape[1])/T[good]))
    # Adjacent columns carrying a high pixel flux may also be saturating.
    high=(np.median(P[good],axis=0).max(axis=0)>1.65e5).sum()
    assert 2<=peak<=P.shape[2]-3
    W=P[:,:,np.arange(P.shape[2])!=peak]
    off=maximum_filter1d(covered,size=5,mode='constant')==0
    folds=np.arange(len(t))*10//len(t)
    Z=np.column_stack((a['POS_CORR1'],a['POS_CORR2'],(t-t.mean())/44))
    ans=apply(t,h,good,X,T,W,off,folds,Z,peak,row0)
    return dict(name=row.pl_name,campaign=row.segment,channel=chan,depth_ppm=row.depth*1.e6,
        image_rows=P.shape[1],image_cols=P.shape[2],col=peak,row_origin=row0,n_high_columns=high,
        omitted_fraction=col[peak]/np.median(T[good]),**ans)

if __name__=='__main__':
    check=apply(*tr.inputs(),7,6,verify=True)
    print('HD 139139 verified',check['direct'],check['inferred'])
    df=cases()
    out=[]
    for row in df.itertuples():
        path=SCR/(row.file[:20]+row.pl_name.replace(' ','_')+'.json')
        if not path.exists():
            result=run(row,df)
            pd.Series(result).to_json(path,double_precision=14)
        result=pd.read_json(path,typ='series').to_dict()
        out.append(result)
        print(datetime.now(timezone.utc).isoformat(timespec='seconds'),row.pl_name,row.segment,round(result['ratio'],3),result['reliable'],round(result['difference_rank'],4))
    pd.DataFrame(out).to_csv(ROOT/'results.csv',index=False,float_format='%.10g')
