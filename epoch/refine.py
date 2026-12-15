"""Spectroscopic conjunction, orbital phase of the WISE maximum and group errors."""
from velocities import *
sys.path.insert(0,str(ROOT.parent/'phase'))
from wise import visit,series
N=4096
G=pd.read_csv(ROOT/'ground.csv')
R=pd.read_csv(ROOT/'velocities.csv')
TIMES=pd.read_csv(ROOT.parent/'phase'/'wise.csv')
TIMES=TIMES[(TIMES.source=='LHS1817')&TIMES.quality&(TIMES.band.isin([2,3]))].copy()
TIMES['bjd']=T0+P*(np.rint((TIMES.bjd-T0)/P-TIMES.phase)+TIMES.phase)
VISITS={(run,j):visit(g) for (run,j),g in TIMES.groupby(['run','band'])}
AT=VISITS['four',2].bjd.mean()
HARM=pd.read_csv(ROOT.parent/'phase'/'harmonics.csv')
HARM=HARM[(HARM.source=='LHS1817')&(HARM.band==2)]
WGT={r.run:r.fit_peak_err**(-2) for r in HARM.itertuples()}

def dataset(mode='joint',band='rv',drop=None):
    records=[]
    if mode!='gaia':
        records.append(G[['bjd','rv','group']].assign(inst='ground'))
    if mode!='ground':
        z=R[R.group!=drop] if drop is not None else R
        records.append(z[['bjd',band,'group']].rename(columns={band:'rv'}).assign(inst='gaia'))
    return pd.concat(records,ignore_index=True)

def design(q,t,inst,ell):
    # q = K, phase correction at T0 (cycles), slope (cycles/1000 days),
    # optional K e cos omega and K e sin omega, then zero points.
    x=(t-T0)/1000.
    ph=2*np.pi*(((t-T0)/P%1)[None,:]+q[:,1,None]+q[:,2,None]*x[None,:])
    sn,cs=np.sin(ph),np.cos(ph)
    K=q[:,0,None]
    z=-K*sn
    dp=-K*cs
    extras=[]
    j=3
    if ell:
        a,b=q[:,3,None],q[:,4,None]
        c2,s2=np.cos(2*ph),np.sin(2*ph)
        z=z+a*(2*cs-c2)-b*s2
        dp=dp+a*(-2*sn+2*s2)-2*b*c2
        extras=[2*cs-c2,-s2]
        j=5
    dp*=2*np.pi
    cols=[-sn,dp,dp*x]+extras
    for i in np.unique(inst):
        c=np.broadcast_to((inst==i).astype(float),sn.shape)
        z=z+q[:,j,None]*c
        cols.append(c)
        j+=1
    return z,np.stack(cols,axis=2)

def iterate(t,v,inst,w,ell,initial=None,niter=9):
    length=3+2*int(ell)+len(np.unique(inst))
    q=np.zeros((len(w),length))
    q[:,0]=125.33
    if initial is not None:q[:]=initial
    for k in range(niter):
        z,M=design(q,t,inst,ell)
        T=np.swapaxes(M*w[:,:,None],1,2)
        H=T@M
        rhs=(T@(v-z)[:,:,None])
        dq=np.linalg.solve(H,rhs)[:,:,0]
        q+=dq
        if np.max(abs(dq))<1.e-9:break
    return q,(v-design(q,t,inst,ell)[0]),np.max(abs(dq),axis=1)

def evaluate(a,ell=False):
    t,v,inst=[a[k].to_numpy() for k in ['bjd','rv','inst']]
    w=np.ones((1,len(a)))
    for k in range(5):
        q,rem,err=iterate(t,v,inst,w,ell)
        assert err[0]<1.e-5
        for label in np.unique(inst):
            u=inst==label
            w[:,u]=max(np.std(rem[0,u],ddof=1),.5)**(-2)
    return q[0],w[0],rem[0]

def summarize(q):
    p=1/(1/P+q[:,2]/1000.)
    data=dict(period=p,period_change_s=(p-P)*86400.,epoch=T0-p*q[:,1],
              advance_cycles=q[:,1]+q[:,2]*(AT-T0)/1000.,amplitude=q[:,0])
    return pd.DataFrame(data)

def central():
    rows=[]
    for mode,band,ell in [('ground','rv',False),('gaia','rv',False),('joint','rv',False),
                           ('joint','blue',False),('joint','red',False),('joint','rv',True)]:
        a=dataset(mode,band)
        q,w,res=evaluate(a,ell)
        row=summarize(q[None,:]).iloc[0].to_dict()
        for i,k in enumerate(sorted(set(a.inst))):
            row[k+'_zero']=q[(5 if ell else 3)+i]
            row[k+'_scatter']=np.std(res[a.inst==k],ddof=1)
        if ell:
            row.update(ecos=q[3]/q[0],esin=q[4]/q[0])
        row.update(phase_summary(q[None,:],None)[0])
        rows.append(dict(mode=mode,band=band,elliptic=ell,**row))
    f=pd.DataFrame(rows)
    f.to_csv(ROOT/'fits.csv',index=False,float_format='%.16g')
    print(f[['mode','band','elliptic','period_change_s','advance_cycles','amplitude','ground_scatter','gaia_scatter',
             'mar_W2','sep_W2','combined_W2','ecos','esin']].round(5).to_string(index=False),flush=True)

def phase_summary(q,rng):
    # A single vector of scan multiplicities per season preserves simultaneous colors.
    table={}
    n=len(q)
    valid=np.ones(n,dtype=bool)
    for run,name in [('four','mar'),('three','sep')]:
        ids=VISITS[run,2].scan_id.to_list()
        if rng is None:weight=np.ones((n,len(ids)))
        else:weight=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=n)
        for band in [2,3]:
            u=VISITS[run,band]
            index=[ids.index(k) for k in u.scan_id]
            w=weight[:,index]
            ok=(w>0).sum(axis=1)>=6
            valid&=ok
            t,y,e=series(u)
            theta=2*np.pi*((t-T0)/P%1+q[:,1,None]+q[:,2,None]*(t-T0)/1000.)
            A=np.stack([np.ones_like(theta),np.cos(theta),np.sin(theta)],axis=2)
            wt=w/e**2
            wt[~ok]=1/e**2
            L=np.swapaxes(A*wt[:,:,None],1,2)
            sol=np.linalg.solve(L@A,(L@y)[:,:,None])[:,:,0]
            table[name+'_W'+str(band)]=np.arctan2(sol[:,2],sol[:,1])/(2*np.pi)
    table['combined_W2']=(table['mar_W2']*WGT['four']+table['sep_W2']*WGT['three'])/sum(WGT.values())
    if rng is None:return {k:float(v[0]) for k,v in table.items()},valid
    return pd.DataFrame(table),valid

def omissions():
    rows=[]
    for i in np.unique(R.group):
        a=dataset(drop=i)
        q,w,res=evaluate(a)
        row=summarize(q[None,:]).iloc[0].to_dict()
        row.update(phase_summary(q[None,:],None)[0])
        rows.append(dict(omitted=i,dropped=(R.group==i).sum(),**row))
    f=pd.DataFrame(rows)
    print(f[['advance_cycles','combined_W2','period_change_s']].agg(['min','max']).to_string())
    f.to_csv(ROOT/'omissions.csv',index=False,float_format='%.15g')

def bootstrap(ell,band):
    a=dataset(band=band)
    q,w,res=evaluate(a,ell)
    t,v,inst=[a[k].to_numpy() for k in ['bjd','rv','inst']]
    rng=np.random.default_rng(62541817)
    cw=[]
    for k in ['ground','gaia']:
        mask=inst==k
        _,g=np.unique(a.group[mask],return_inverse=True)
        m=g.max()+1
        cw.append(rng.multinomial(m,np.full(m,1/m),size=N)[:,g])
    W=np.column_stack(cw)*w
    records=[]
    for j in range(0,N,256):
        params,_,eps=iterate(t,v,inst,W[j:j+256],ell,initial=q,niter=19)
        assert np.isfinite(params).all()
        trial=summarize(params)
        phases,valid=phase_summary(params,rng)
        trial=pd.concat([trial,phases],axis=1)
        trial['enough_scans']=valid
        trial['converged']=eps<1.e-5
        records.append(trial)
    out=pd.concat(records,ignore_index=True)
    label='eccentric' if ell else band
    out.to_csv(ROOT/f'{label}.csv.gz',index=False,float_format='%.15g',compression=dict(method='gzip',mtime=0))
    good=out[out.enough_scans&out.converged]
    qnt=good.select_dtypes('number').quantile([.025,.16,.50,.84,.975])
    qnt['model']=label
    qnt['usable']=len(good)
    qnt['enough_scans']=out.enough_scans.sum()
    qnt['converged']=out.converged.sum()
    print(label,len(good),out.enough_scans.sum(),out.converged.sum(),qnt[['period_change_s','mar_W2','sep_W2','combined_W2']].round(5).to_string(),flush=True)
    return qnt

if __name__=='__main__':
    central()
    omissions()
    intervals=pd.concat([bootstrap(False,k) for k in ['rv','blue','red']]+[bootstrap(True,'rv')])
    intervals.index.name='quantile'
    intervals.to_csv(ROOT/'intervals.csv',float_format='%.15g')
