"""Broad emission as a sign check, alternative filters and a shifted-grid diagnostic."""
from experiment import *
from scipy.ndimage import gaussian_filter1d
from scipy.stats import rankdata
import sys
BAND=1420.40575177
SIGMAS=(2.4,15.)
def broad_curve(f,x):
    n=256
    size=(len(f)//n)*n
    nu=f[:size].reshape(-1,n).mean(axis=1)/1.e6
    y=np.median(np.median(x,axis=0)[:size].reshape(-1,n),axis=1).astype(float)
    smooth=gaussian_filter1d(y,4000./np.mean(np.diff(nu)*1.e6))
    idx=smooth.argmax()
    assert 2<idx<len(y)-3
    a,b,c=smooth[idx-1:idx+2]
    shift=(a-c)/2/(a-2*b+c)
    peak=nu[idx]+shift*(nu[idx+1]-nu[idx])
    return nu,smooth/np.median(smooth),peak

def alternative(i,q,tracks,folder):
    r=q.iloc[i]
    p=folder/f'{r.key}.npz'
    if p.exists():return
    with np.load(SCR/(r.key+'.npz')) as z:
        f=1.e6*z['frequency_MHz'];x=z['power']
    dnu=(f[-1]-f[0])/(len(f)-1)
    nu,power,peak=broad_curve(f,x)
    v=tracks['system'][i,:,1].mean()
    diagnostics=dict(broad_mhz=peak,co_moving_mhz=peak/v,observer_hz=1.e6*BAND*(v-1.),
                     nu=nu,spectrum=power)
    from scipy.ndimage import correlate1d
    y=np.zeros((len(SIGMAS),len(FRAMES),len(GRID)),dtype=float)
    for it,u in enumerate(x):
        z,_=normalize(u)
        for k,body in enumerate(FRAMES):
            rate=tracks[body][i,it]
            width=abs(rate[2]-rate[0])*CENTER/dnu
            ix=(GRID*rate[1]-f[0])/dnu
            for b,sigma in enumerate(SIGMAS):
                size=int(np.ceil(width/2+sigma*5))
                h=line(np.arange(-size,size+1,dtype=float),width,sigma)
                start=int(np.floor(ix.min()))-size-2
                stop=int(np.ceil(ix.max()))+size+2
                assert start>0 and stop<len(z)
                response=correlate1d(z[start:stop],h/np.linalg.norm(h))
                y[b,k]+=np.interp(ix-start,np.arange(len(response)),response)
    scores=np.apply_along_axis(robust,-1,y).astype('f4')
    with p.with_suffix('.tmp').open('wb') as b:
        np.savez(b,scores=scores,**diagnostics)
    p.with_suffix('.tmp').replace(p)
    print(datetime.now(timezone.utc).isoformat(timespec='seconds'),r.key,round(peak/v,7),flush=True)

def shifted_test():
    # Exploratory. Slide all twelve fixed coordinates by the same number
    # of bins, wrapping around this finite search grid. Retain correlations.
    prior=pd.read_csv(ROOT/'early.csv')
    with np.load(SCR/'late_totals.npz') as z:t=z['total']
    grid=np.arange(len(GRID))
    all_p=[];indices=[]
    for i,body in enumerate(FRAMES):
        a,b,d=t[:,i]
        pon=rankdata(-a,method='max')/len(GRID)
        pdiff=rankdata(-d,method='max')/len(GRID)
        for row in prior[prior.frame==body].itertuples():
            all_p.append(np.maximum(pon,pdiff)[(grid+row.idx)%len(GRID)])
            indices.append((body,row.rank))
    tests=np.array(all_p)
    mins=tests.min(axis=0)
    k=tests[:,0].argmin()
    out=dict(best_frame=indices[k][0],rank=indices[k][1],max_rank=float(mins[0]),
        same_or_better=int((mins<=mins[0]).sum()),total=len(GRID),
        shifted_fraction=float((mins<=mins[0]).mean()))
    (ROOT/'shifted.json').write_text(json.dumps(out,indent=2))
    print(out)

def summary(folder):
    keys=table()
    line_rows=[];spectra=[]
    freq=np.linspace(1420.18,1420.68,601)
    records=[]
    for i,r in keys.iterrows():
        with np.load(folder/f'{r.key}.npz') as z:
            records.append(z['scores'])
            peak=float(z['broad_mhz'])
            corrected=float(z['co_moving_mhz'])
            line_rows.append(dict(key=r.key,session=r.session,part=r.part,source=r.source,target=r.part%2==0,
                receiver_mhz=peak,corrected_mhz=corrected,projected_khz=float(z['observer_hz'])/1e3))
            if r.part%2==0:
                v=peak/corrected
                spectra.append(pd.DataFrame(dict(key=r.key,session=r.session,mhz=freq,
                    received=np.interp(freq,z['nu'],z['spectrum']),
                    corrected=np.interp(freq*v,z['nu'],z['spectrum']))))
    lines=pd.DataFrame(line_rows)
    lines.to_csv(ROOT/'broad.csv',index=False,float_format='%.13g')
    pd.concat(spectra,ignore_index=True).to_csv(ROOT/'broad_profiles.csv',index=False,float_format='%.11g')
    s=lines[lines.target]
    print('Target peak spans in kHz',1000*np.ptp(s.receiver_mhz),1000*np.ptp(s.corrected_mhz))
    results=[]
    cube=np.stack(records).reshape(8,6,len(SIGMAS),len(FRAMES),len(GRID))
    for b,sigma in enumerate(SIGMAS):
        for split,v in [('early',cube[:4]),('late',cube[4:])]:
            visits=session_scores(v[:,:,b])
            full=aggregate(visits)
            for r in pd.read_csv(ROOT/'early.csv').itertuples():
                j=r.idx
                k=FRAMES.index(r.frame)
                a,o,d=full[:,k]
                results.append(dict(split=split,frame=r.frame,rank=r.rank,sigma_channels=sigma,reference_hz=r.reference_hz,
                    target=a[j],other=o[j],contrast=d[j],rank_on=percentile(a,a[j]),
                    rank_off=percentile(o,o[j]),rank_contrast=percentile(d,d[j])))
    q=pd.DataFrame(results)
    q.to_csv(ROOT/'widths.csv',index=False,float_format='%.12g')
    print(q[(q.frame=='star')&(q['rank']==1)].round(4).to_string(index=False))
if __name__=='__main__':
    shifted_test()
    folder=SCR/('widths_'+file_hash(__file__)[:10])
    folder.mkdir(exist_ok=True)
    with np.load(SCR/'paths.npz') as z:tracks={k:z[k] for k in FRAMES}
    q=table()
    for i in range(len(q)):alternative(i,q,tracks,folder)
    summary(folder)
