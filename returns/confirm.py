"""Evaluate the eight fixed radio predictions on each observation's native grid."""
from blocks import *
from scipy.stats import rankdata

PLACEMENTS=48*np.r_[0,np.arange(-1275,0),np.arange(1,1276)]
TEST=np.arange(-5,6)
SELECTED=np.linspace(1,len(PLACEMENTS)-1,128).astype(int)
LEVELS=[0,.5,1,2,4]
CUT=.05/8

def robust(u):
    v=u.astype(float).reshape(-1,4096)
    d=v-np.median(v,axis=1)[:,None]
    mad=1.4826*np.median(abs(d),axis=1)
    if not (mad>0).all():raise ValueError('flat channels')
    return (d/mad[:,None]).reshape(u.shape)

def power(rec):
    name=f'{rec.star}_{rec.date}_{rec.field}'
    with np.load(SCR/(name+'.npz')) as a:
        f,p=a['f'],a['p']
        ts,start=float(a['tsamp']),float(a['tstart'])
    x=robust(p)
    n=len(p)
    step=np.median(np.diff(f))
    assert np.max(abs(f-f[0]-np.arange(len(f))*(f[-1]-f[0])/(len(f)-1)))<1.e-4
    step=(f[-1]-f[0])/(len(f)-1)
    t=(start-rec.reference_time)*86400+(np.arange(n)+.5)*ts
    expect=rec.reference_hz+t*rec.rate
    where=(expect-f[0])/step
    width=np.hypot(1.,ts*rec.rate/step/np.sqrt(12))
    L=int(np.ceil(13.5*width))
    grid=np.arange(-L,L+1)
    out=np.empty((len(PLACEMENTS),len(TEST),n))
    injected=np.empty((len(LEVELS),len(SELECTED),len(TEST),n)) if rec.field==0 and rec.date=='late' else None
    for i,c in enumerate(where):
        mid=int(np.rint(c))
        a=(grid+mid-c)/width
        core=np.exp(-.5*a*a)
        ref=np.exp(-.5*(a-8)**2)+np.exp(-.5*(a+8)**2)
        ker=core-ref*(core.sum()/ref.sum())
        ker=ker/(ker@core)
        assert abs(ker.sum())<1.e-10
        idx=mid+PLACEMENTS[:,None]+TEST
        assert idx.min()>L and idx.max()<len(f)-L
        out[:,:,i]=np.correlate(np.clip(x[i],-5,12),ker,mode='valid')[idx-L]
        if injected is not None:
            rows=x[i,idx[SELECTED,:,None]+grid]
            trigger=np.exp(-.5*((a[None,:]+TEST[:,None]/width)**2))
            for j,k in enumerate(LEVELS):
                injected[j,:,:,i]=np.sum(np.clip(rows+k*trigger[None,:,:],-5,12)*ker,axis=2)
            assert np.allclose(injected[0,:,:,i],out[SELECTED,:,i],atol=1.e-8)
    z=out.sum(axis=2)
    loc=np.median(z[:,5])
    scale=1.4826*np.median(abs(z[:,5]-loc))
    assert scale>0
    return dict(raw=out,score=(z-loc)/scale,location=loc,scale=scale,step=step,
                n=n,injection=injected)

def rank(x):
    return rankdata(-x,method='max')/len(x)

def test_epoch(star,label,fields):
    z=[power(r) for r in fields.itertuples()]
    target=z[0]
    imax=target['score'].argmax(axis=1)
    peaks=np.stack([q['score'].max(axis=1) for q in z],axis=1)
    r=np.column_stack([rank(p) for p in peaks.T])
    veto=np.minimum(r[:,1],r[:,2])<=.01
    delta=peaks[:,0]-np.maximum(peaks[:,1],peaks[:,2])
    dc=rank(delta)
    pos=(target['raw'][np.arange(len(peaks)),imax,:]>0).sum(axis=1)
    passed=(r[:,0]<=CUT)&(dc<=CUT)&~veto&(3*pos>=2*target['n'])
    q=dict(star=star,date=label,step_hz=target['step'],integrations=target['n'],signs=int(pos[0]),
           best_offset_hz=target['step']*TEST[imax[0]],on=peaks[0,0],off1=peaks[0,1],off2=peaks[0,2],
           on_rank=r[0,0],off1_rank=r[0,1],off2_rank=r[0,2],contrast_rank=dc[0],passes=passed[0],
           false_placements=int(passed[1:].sum()))
    null=pd.DataFrame(dict(shift=PLACEMENTS,on=peaks[:,0],off1=peaks[:,1],off2=peaks[:,2],positive=pos,passes=passed))
    null.to_csv(SCR/f'{star}_{label}_controls.csv',index=False,float_format='%.10g')
    if label=='early':return q,[]
    inserted=[]
    def rank_replacing(old,new):
        return (np.searchsorted(np.sort(-old),-new,side='right')+1-(old[SELECTED]>=new).astype(int))/len(old)
    for k,Y in zip(LEVELS,target['injection']):
        s=(Y.sum(axis=2)-target['location'])/target['scale']
        w=s.argmax(axis=1)
        p=s.max(axis=1)
        c=p-np.maximum(peaks[SELECTED,1],peaks[SELECTED,2])
        count=(Y[np.arange(len(w)),w,:]>0).sum(axis=1)
        test=(rank_replacing(peaks[:,0],p)<=CUT)&(rank_replacing(delta,c)<=CUT)&~veto[SELECTED]&(3*count>=2*target['n'])
        if k==0:assert np.array_equal(test,passed[SELECTED])
        inserted.append(dict(star=star,peak=k,trials=len(test),recovered=int(test.sum())))
    return q,inserted

def main(partial=False):
    a=pd.read_csv(ROOT/'archive.csv')
    records=[]
    trials=[]
    for (star,label),v in a.groupby(['star','date'],sort=False):
        if not all((SCR/f'{star}_{label}_{j}.npz').exists() for j in range(3)):
            if not partial:print('Incomplete',star,label,flush=True)
            continue
        row,power_table=test_epoch(star,label,v.sort_values('field'))
        records.append(row)
        trials.extend(power_table)
        print(star,label,round(row['on'],2),row['signs'],round(row['on_rank'],4),
              round(row['contrast_rank'],4),row['passes'],[v['recovered'] for v in power_table],flush=True)
    if records:
        dest=SCR if partial else ROOT
        pd.DataFrame(records).to_csv(dest/'checks.csv',index=False,float_format='%.10g')
        pd.DataFrame(trials).to_csv(dest/'recovery.csv',index=False)

if __name__=='__main__':main('--partial' in sys.argv)
