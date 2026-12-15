"""Post-pipeline sensitivity with continuous injection phases and real sampling gaps."""
import numpy as np
import pandas as pd
from metadata import ROOT,CACHE
from inference import data
from archive import load
from detect import valid,floors,search

STEP=120./86400.
AMPLITUDES=(3.,5.,10.,20.)
REPS=8
SEED=890328


def prepared(row):
    d=load(row.TICID,row.sector)
    good=valid(d,row.start,row.end)
    noise=floors(d,good)
    hits=search(d,good,noise,signs=(1,))[1]
    finite=np.flatnonzero(np.isfinite(d['time']))
    assert np.all(np.diff(d['time'][finite])>0)
    return d,good,noise,hits,finite


def inject(prep,center,width):
    """Process all amplitude levels on a common real-data location.

    The sector-wide floors are fixed at their pre-injection values. A pulse
    changes only scores whose sidebands, guard or pulse overlap the injection.
    Evaluate those locally and retain the strongest unaffected competitor.
    """
    d,good,noise,hits,finite=prep
    ix=np.argmin(abs(d['time'][finite]-center))
    j=finite[ix]
    zero=[(np.nan,0.)]*len(AMPLITUDES)
    if abs(d['time'][j]-center)>4*STEP:return zero
    lo=max(0,j-32)
    hi=min(len(good),j+33)
    local={k:v[lo:hi].copy() for k,v in d.items()}
    center_offset=(local['time']-center)/STEP
    exposure=np.clip(np.minimum(center_offset+.5,width/2)-np.maximum(center_offset-.5,-width/2),0.,1.)
    exposure=np.nan_to_num(exposure)
    if not np.any((exposure>0)&good[lo:hi]):return zero
    # Half of the longest window is 11 samples. Even with fractional phase,
    # all perturbed candidates must be within 18 samples of the nearest centre.
    affected=np.flatnonzero(exposure>0)+lo
    i0=max(0,int(affected.min())-11)
    i1=int(affected.max())+11
    unaffected=hits[(hits[:,0]<i0)|(hits[:,0]>i1)]
    prev=unaffected[0,2] if len(unaffected) else 0.
    ans=[]
    for amp in AMPLITUDES:
        for k in ('sap','pdc'):
            local[k]=d[k][lo:hi]+exposure*amp*noise[k]
        x=search(local,good[lo:hi],noise,signs=(1,))[1]
        x=x[(x[:,0]+lo>=i0)&(x[:,0]+lo<=i1)]
        if len(x)==0 or x[0,2]<=prev:
            ans.append((np.nan,0.));continue
        point=int(x[0,0])
        t=local['time'][point]
        recovery=abs(t-center)<=1.01*STEP and exposure[point]>0
        ans.append((t,x[0,2]) if recovery else (np.nan,0.))
    return ans


def main():
    rng=np.random.default_rng(SEED)
    a=data('discovery')
    h=data('holdout')
    a=a[a.usable].sort_values('source_id').reset_index(drop=True)
    h=h[h.usable].sort_values(['source_id','tc'])
    ids=np.intersect1d(a.source_id,h.source_id)
    rng.shuffle(ids)
    nos=np.setdiff1d(a.source_id,h.source_id)
    rng.shuffle(nos)
    selected=np.r_[ids[:96],nos[:96]]
    rows=[]
    for i,uid in enumerate(selected):
        r=next(a[a.source_id==uid].itertuples())
        follow=h[h.source_id==uid]
        second=len(follow)>0
        if second:
            b=list(follow.itertuples())[rng.integers(len(follow))]
            y=prepared(b)
            sigma=np.sqrt(b.sigma_d**2-(r.sd_plx_d*b.sd_plx_d/r.sigma_d)**2)
        x=prepared(r)
        for rep in range(REPS):
            latent,ea,eb=rng.normal(size=3)
            ta=r.tc+latent*r.sd_plx_d+ea*np.sqrt(r.sigma_d**2-r.sd_plx_d**2)
            if second:tb=b.tc+latent*b.sd_plx_d+eb*np.sqrt(b.sigma_d**2-b.sd_plx_d**2)
            for width in (3,5):
                pa=inject(x,ta,width)
                if second:pb=inject(y,tb,width)
                for k,amp in enumerate(AMPLITUDES):
                    pt,score=pa[k]
                    hit=bool(np.isfinite(pt))
                    gate=bool(hit and abs(pt-r.tc)<=2*r.sigma_d)
                    rec=dict(source_id=uid,TICID=r.TICID,sector=r.sector,rep=rep,width_min=width*2,
                             amplitude=amp,repeat=second,peak=hit,timing=gate,high=gate and score>=8,
                             pdc_ppm=amp*x[2]['pdc']/r.pdc_med*1e6)
                    if second:
                        pt2,s2=pb[k]
                        target=b.tc+(pt-r.tc)*b.sd_plx_d*r.sd_plx_d/r.sigma_d**2
                        hit2=bool(hit and np.isfinite(pt2))
                        gate2=bool(gate and hit2 and abs(pt2-target)<=2*sigma)
                        rec.update(sector_B=b.sector,both_peaks=hit2,both_timing=gate2,
                                   both_high=gate2 and score>=8 and s2>=8)
                    rows.append(rec)
        if (i+1)%12==0:print('Injected systems',i+1,'of',len(selected),flush=True)
    allrows=pd.DataFrame(rows)
    allrows.to_csv(ROOT/'injected.csv.gz',index=False,float_format='%.11g',compression={'method':'gzip','mtime':0})
    counts=[]
    # Distinct repeat and non-repeat denominators allow reweighting to the
    # actual numbers of usable hosts, rather than equal artificial strata.
    for (width,amp),tab in allrows.groupby(['width_min','amplitude']):
        rec=dict(width_min=width,amplitude=amp,systems=len(selected),repeat_systems=min(len(ids),96),
                 repeats_per_system=REPS,usable=len(a),usable_with_repeat=len(ids),
                 median_injected_ppm=tab.pdc_ppm.median())
        for col in ['peak','timing','high']:
            v=tab.groupby('repeat')[col].mean()
            rec['A_'+col]=(v.loc[True]*len(ids)+v.loc[False]*len(nos))/len(a)
        for col in ['both_peaks','both_timing','both_high']:
            rec[col]=tab.loc[tab.repeat,col].astype(float).mean()
        counts.append(rec)
    report=pd.DataFrame(counts)
    report.to_csv(ROOT/'recovery.csv',index=False,float_format='%.8g')
    print(report.round(4).to_string(index=False),flush=True)


if __name__=='__main__':main()
