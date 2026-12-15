"""Paired line tests with frequency offsets that keep the 1 kHz background phase."""
from collect import read
from forecast import ROOT,SCR,dt,step,pd,np
from scipy.stats import rankdata

PLACEMENTS=np.r_[0,np.arange(-240,-12),np.arange(13,241)]*1000
assert len(PLACEMENTS)==457
PEAK=np.array([.0920,.1165,.0488])

def measure(f,p,row):
    # Evaluate all fractional centres directly. No gridding of Doppler corrections.
    width=np.hypot(row.sigma_hz,row.slope_hz_s*dt/np.sqrt(12))
    x=np.arange(-int(np.ceil(10*width/step)),int(np.ceil(10*width/step))+1)
    results=[]
    for j in range(16):
        centre=row.mid_hz+row.slope_hz_s*(j-7.5)*dt+PLACEMENTS
        idx=np.rint((centre-f[0])/step).astype(int)[:,None]+x
        assert idx.min()>0 and idx.max()<len(f)
        delta=(f[idx]-centre[:,None])/width
        core=np.exp(-.5*delta**2)
        ref=np.exp(-.5*(delta-6)**2)+np.exp(-.5*(delta+6)**2)
        weights=core-ref*(core.sum(axis=1)/ref.sum(axis=1))[:,None]
        weights/=(weights*core).sum(axis=1)[:,None]
        assert np.allclose(weights.sum(axis=1),0,atol=1.e-10)
        values=p[j,idx].astype(float)/np.median(p[j])
        response=(weights*values).sum(axis=1)
        if row.scan%2==0:
            amp=PEAK[row.scan//2]
            # Adding a Gaussian of this peak in units of the original median has
            # this exact linear action on the filter for each translated placement.
            assert np.allclose((weights*(values+amp*core)).sum(axis=1),response+amp,atol=1.e-10)
        results.append(response)
    return np.array(results).T

def ranks(v):
    return rankdata(-v,method='max')/len(v)

def assess(data):
    q,v=data[:,::2],data[:,1::2]
    off_ranks=np.column_stack([ranks(x) for x in v.T])
    veto=((off_ranks<=.01)&(v>0)).any(axis=1)
    low=q.min(axis=1)
    contrast=q.mean(axis=1)-v.mean(axis=1)
    tests,bench=[],[]
    for k in (0,.25,.5,1.):
        x=q+k*PEAK
        minimum=x.min(axis=1)
        difference=x.mean(axis=1)-v.mean(axis=1)
        # Compare each injected placement to the original distribution excluding
        # its own unmodified value, counting ties against the test.
        ranks1=np.array([(np.count_nonzero(low>=u)+1-(low[j]>=u))/len(low) for j,u in enumerate(minimum)])
        ranks2=np.array([(np.count_nonzero(contrast>=u)+1-(contrast[j]>=u))/len(low) for j,u in enumerate(difference)])
        passed=(minimum>0)&(ranks1<=.025)&(ranks2<=.025)&~veto
        if not k:
            assert np.array_equal(ranks1,ranks(low)) and np.array_equal(ranks2,ranks(contrast))
            for j,a in enumerate(PLACEMENTS):
                tests.append(dict(offset_hz=a,minimum=low[j],contrast=contrast[j],rank_min=ranks1[j],
                       rank_contrast=ranks2[j],veto=bool(veto[j]),passed=bool(passed[j])))
        bench.append(dict(scale=k,trials=len(passed)-1,passed=int(passed[1:].sum()),
                          target_passed=int(((minimum>0)&(ranks1<=.025)&(ranks2<=.025))[1:].sum())))
    return pd.DataFrame(tests),pd.DataFrame(bench)

def main():
    tracks=pd.read_csv(ROOT/'tracks.csv')
    maps={k:np.zeros((457,6)) for k in ('sky','receiver')}
    rows=[]
    for j in range(6):
        f,p,header=read(j)
        for row in tracks.query('scan==@j').itertuples():
            z=measure(f,p,row)
            amp=z.mean(axis=1)
            maps[row.frame][:,j]=amp
            rows.append(dict(frame=row.frame,scan=j,source=row.source,mid_hz=row.mid_hz,amplitude=amp[0],
                         rank=ranks(amp)[0],positive_rows=int((z[0]>0).sum()),
                         scatter=1.4826*np.median(abs(amp-np.median(amp)))))
    rows=pd.DataFrame(rows)
    rows.to_csv(ROOT/'measurements.csv',index=False,float_format='%.15g')
    print(rows[['frame','scan','source','amplitude','scatter','rank','positive_rows']].round(5).to_string(index=False))
    results,power=[],[]
    for name,s in maps.items():
        tab,bench=assess(s)
        tab['frame']=bench['frame']=name
        for j in range(6):
            tab[f'scan_{j}']=s[:,j]
        results.append(tab)
        power.append(bench)
    tab=pd.concat(results,ignore_index=True)
    bench=pd.concat(power,ignore_index=True)
    print(tab.query('offset_hz==0').iloc[:,:8].to_string(index=False))
    print(bench.to_string(index=False))
    tab.to_csv(ROOT/'translations.csv',index=False,float_format='%.12g')
    bench.to_csv(ROOT/'sensitivity.csv',index=False)
    B=np.hstack([maps['sky'],maps['receiver']])
    M=np.median(B,axis=0)
    Z=(B-M)/(1.4826*np.median(abs(B-M),axis=0))
    family=pd.DataFrame(dict(offset_hz=PLACEMENTS,highest_response=B.max(axis=1),highest_standardized=Z.max(axis=1)))
    family.to_csv(ROOT/'family.csv',index=False,float_format='%.10g')
    print('Maximal raw and standardized ranks',int((B.max(axis=1)>=B[0].max()).sum()),int((Z.max(axis=1)>=Z[0].max()).sum()))
if __name__=='__main__':
    main()
