"""Use the distant band alone to predict MLc6 at each integration."""
from remote_clock import *
from scipy.optimize import minimize
RATIO=919/880
def reference(freq,y,start,dr,ts):
    f=freq*1.e6
    t=(np.arange(16)+.5)*ts
    hz=np.median(np.diff(f))
    z=np.clip(normalize(y),-5,20)
    use=abs(f-start-8*ts*dr)<160
    part=z[:,use]
    delta=f[use]-start
    def objective(p):
        # Work in relative Hz so finite-difference steps remain representable.
        c=p[0]+t*(dr+p[1]*.01)
        sig=scale(dr+p[1]*.01,ts,hz)*hz
        m=np.exp(-.5*((delta[None,:]-c[:,None])/sig)**2)
        return -np.sum(m*part/np.linalg.norm(m,axis=1)[:,None])
    v=min((minimize(objective,[a,b],bounds=[(-50,50),(-6,6)],method='L-BFGS-B')
           for a in range(-48,49,8) for b in (-5,0,5)),key=lambda r:r.fun)
    f0=start+v.x[0];slope=dr+v.x[1]*.01
    c=(f0+t*slope-f[0])/hz
    shifts,p,_=projection(z,c,scale(slope,ts,hz))
    s=score(p.sum(0))[shifts==0][0]
    return f0,slope,s
def main():
    q,d,m=matches()
    frames,hdr=read()
    target=pd.read_csv(ROOT/'tracks.csv')
    records=[];spectra=[]
    off=[]
    for r in q[q.candidate=='mlc6'].itertuples():
        u=d[(d.scan==r.other_scan)&(abs(d.freq-1375005860)<2300)]
        assert len(u)==1
        z=u.iloc[0]
        with np.load(SCR/f'anchor{r.scan}.npz') as ar:
            assert abs(float(ar['mjd'])-r.tstart)<1.e-7 and abs(float(ar['step'])-r.tsamp)<1.e-6
            f0,v,s=reference(ar['freq'],ar['power'],float(z.freq),float(z.drift),r.tsamp)
        fp,vp=f0*RATIO,v*RATIO
        state=measure(frames['mlc6'][r.scan],r,fp,vp)
        c=2047+(fp-r.mid_MHz*1.e6+vp*(times(r)-r.start_seconds))/r.channel_hz
        z0=normalize(frames['mlc6'][r.scan])
        shifts,p,w=projection(np.clip(z0,-4,9),c,scale(vp,r.tsamp,r.channel_hz))
        sub=pd.Series(p.sum(axis=0),index=shifts)
        s0=score(sub.to_numpy())
        spectra.extend([dict(scan=r.scan,delta_hz=k*r.channel_hz,score=x) for k,x in zip(shifts,s0) if abs(k)<=30])
        out=dict(scan=r.scan,source=r.source,row=int(z.row),catalogue_hz=z.freq,catalogue_drift=z.drift,
                 fitted_hz=f0,fitted_drift=v,reference_z=s,predicted_hz=fp,predicted_drift=vp,**state)
        if r.scan%2==0:
            t=target[(target.scan==r.scan)&(target.candidate=='mlc6')].iloc[0]
            out.update(mid_error_hz=fp+vp*r.tsamp*8-(r.mid_MHz*1.e6+t.offset),drift_error=vp-t.slope)
        else:off.append(sub)
        records.append(out)
    table=pd.DataFrame(records)
    table.to_csv(ROOT/'anchor_test.csv',index=False)
    pd.DataFrame(spectra).to_csv(ROOT/'anchor_profiles.csv',index=False)
    common=pd.concat(off,axis=1).dropna()
    rows=[]
    for j in [-1,0,1,2]:
        y=common.sum(axis=1)
        if j>=0:y-=common.iloc[:,j]
        rows.append(dict(omit_scan=-1 if j<0 else 2*j+1,n=len(y),higher=int((y>=y[0]).sum()),
             fraction=float(np.mean(y>=y[0])),z=float(score(y)[0]),peak_shift_hz=y.idxmax()*r.channel_hz))
    pd.DataFrame(rows).to_csv(ROOT/'anchor_stack.csv',index=False)
    print(table[['scan','reference_z','mid_error_hz','drift_error','z','rank','top_shift','positive_rows']].round(4).to_string(index=False))
    print(pd.DataFrame(rows).round(5).to_string(index=False))
if __name__=='__main__':main()
