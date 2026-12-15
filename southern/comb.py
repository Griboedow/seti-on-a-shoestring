"""Extrapolate from six peaks into an unused part of p48 and five other scans."""
from calibrate import *
from scipy.ndimage import maximum_filter1d

CENTRE=3427448666.
START,STOP=244619184,244664324
ORDERS=np.array([-1,0,1,5,6,9])

def ticks(r,first,stop):
    return (r.fch1+np.arange(first,stop)*r.foff)*1.e6

def original(r):
    y=subset(r,START,STOP)
    f=ticks(r,START,STOP)
    t=(np.arange(len(y))+.5)*r.tsamp
    out=[]
    for i,dt in enumerate(t):
        z=robust(y[i])
        for n in ORDERS:
            idx=np.where(abs(f-(CENTRE+9842.5*n-.04*dt))<13.)[0]
            j=idx[np.argmax(z[idx])]
            out.append(dict(row=i,seconds=dt,order=n,offset_hz=f[j]-CENTRE,power=z[j],keep=z[j]>5))
    data=pd.DataFrame(out)
    g=data[data.keep]
    x=np.stack([np.ones(len(g)),g.order,g.seconds],axis=1)
    fit=np.linalg.lstsq(x,g.offset_hz,rcond=None)[0]
    data["residual"]=data.offset_hz-(fit[0]+data.order*fit[1]+data.seconds*fit[2])
    data.to_csv(ROOT/"training_teeth.csv",index=False,lineterminator="\n")
    print("Fit",len(g),fit,"RMS",np.sqrt(np.mean(data.residual[data.keep]**2)),flush=True)
    return fit

def measure(r,r0,fit):
    zero,step,drift=fit
    base=CENTRE+zero
    delta=r.foff*1.e6
    half=int(.5*step/delta)
    shifts=np.arange(-half,half+1)
    delay=(r.tstart-r0.tstart)*86400
    dt=delay+r.tsamp*(np.arange(r.nt)+.5)
    orders=np.arange(-int(700000/step),int(700000/step)+1)
    guard=ticks(r0,START,STOP)[[0,-1]]
    pred=base+orders*step
    # Keep even the outermost translation clear of the fitting slice.
    safe=(pred<guard[0]-1000-step/2-160)|(pred>guard[1]+1000+step/2+160)
    orders=orders[safe]
    lo=int((base-708000-r.fch1*1.e6)/delta)
    hi=int((base+708000-r.fch1*1.e6)/delta)
    y=subset(r,lo,hi)
    digest=hashlib.sha256(y.astype("<f4").tobytes()).hexdigest()
    f=ticks(r,lo,hi)
    near=np.arange(-int(20./delta),int(20./delta)+1)
    wide=np.arange(-half-80,half+81)
    tracks=(base+orders[None,:]*step+drift*dt[:,None]-f[0])/delta
    stack=np.zeros((len(orders),len(wide)))
    row_scores=[]
    for i,line in enumerate(y):
        z=robust(line)
        indices=tracks[i,:,None]+wide
        assert indices.min()>0 and indices.max()<len(z)-1
        block=np.interp(indices,np.arange(len(z)),z)
        if i>=len(y)-4:stack+=block*.5
        row_scores.append(np.max(block[:,len(wide)//2+near],axis=1).mean())
    responses=maximum_filter1d(stack,size=len(near),axis=1)[:,80:-80]
    assert responses.shape==(len(orders),len(shifts))
    score=responses.mean(axis=0)
    rank=int((score>=score[half]).sum())
    raw=stack[:,len(wide)//2+near]
    peak=near[raw.argmax(axis=1)]*delta
    teeth=pd.DataFrame(dict(key=r.key,order=orders,nominal_hz=base+orders*step,
              shift=peak,power=responses[:,half],median=np.median(responses,axis=1),
              rank=np.sum(responses>=responses[:,[half]],axis=1)))
    trimmed=np.sort(responses,axis=0)[:-5].mean(axis=0)
    stats=dict(key=r.key,target=r.target,delay=delay,teeth=len(orders),score=score[half],
          median=np.median(score),rank=rank,translations=len(shifts),
          trimmed_rank=int((trimmed>=trimmed[half]).sum()),
          optimum_hz=shifts[score.argmax()]*delta,maximum=float(score.max()),
          n8=int((responses[:,half]>=8).sum()),first=lo,stop=hi,power_sha256=digest)
    np.savez_compressed(SCR/f"teeth_{r.key}.npz",orders=orders,score=score,trimmed=trimmed,stack=stack,
                        offsets=wide*delta,shifts=shifts*delta)
    print(r.key,rank,len(shifts),stats["trimmed_rank"],stats["n8"],stats["optimum_hz"],flush=True)
    return stats,teeth,pd.DataFrame(dict(key=r.key,seconds=dt,mean_response=row_scores))

def main():
    q=pairs().set_index("key",drop=False)
    r0=q.loc["p48"]
    fit=original(r0)
    results,teeth,rows=[],[],[]
    for k in range(48,54):
        a,b,c=measure(q.loc[f"p{k}"],r0,fit)
        results.append(a)
        teeth.append(b)
        rows.append(c)
        if "--one" in sys.argv:return
        time.sleep(8)
    for name,g in [("comb",pd.DataFrame(results)),("teeth",pd.concat(teeth)),("comb_rows",pd.concat(rows))]:
        g.to_csv(ROOT/f"{name}.csv",index=False,lineterminator="\n")

if __name__=="__main__":main()
