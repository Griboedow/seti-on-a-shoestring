"""Signal checks on the two Kepler-718 images and measured correction controls."""
import warnings

import numpy as np
import pandas as pd
from astropy.io import fits

from acquire import ROOT,SCRATCH,path
from pixels import measure,read
from diagnostics import subtract,scale

KIC = 7849854


def images(f,p,ids):
    with fits.open(path(f.kepid,f.quarter)) as h:
        y,x = np.where(h[2].data>0)
        ap = (h[2].data[y,x]&2)!=0
        a = h[1].data
        flux = a['FLUX'][:,y,x].astype(float)
        err = a['FLUX_ERR'][:,y,x].astype(float)
        rem = np.nan_to_num(a['COSMIC_RAYS'][:,y,x].astype(float))
    c = p['cadence']
    phase = abs((p['t']-p['epoch']+.5*p['period'])%p['period']-.5*p['period'])
    valid = np.isfinite(p['t'])&((p['quality']&~(16|128|2048))==0)&(phase>.7*p['duration'])
    valid &= np.isfinite(flux[:,ap]+err[:,ap]).all(axis=1)&(err[:,ap]>0).all(axis=1)
    sides = []
    for sign in (-1,1):
        wanted = c[ids,None]+sign*np.arange(1,5)
        js = np.searchsorted(c,wanted).clip(max=len(c)-1)
        good = valid[js]&(c[js]==wanted)
        assert np.all(good.sum(axis=1)>=3)
        sides.append(np.where(good,js,len(c)))
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore','All-NaN slice encountered')
        diff = subtract(np.r_[flux,np.full((1,len(x)),np.nan)],ids,sides)
        usual = np.nanmedian(flux[p['outside']],axis=0).clip(min=0.)
    np.testing.assert_allclose(diff[:,ap],p['diff'][np.searchsorted(p['outside'],ids)])
    return np.column_stack((x,y)),ap,diff,rem[ids],usual


def star(info,host,events):
    _,p = read(host,info)
    ids = p['outside']
    xy,ap,diff,rem,usual = images(info,p,ids)
    good = ((p['quality'][ids]&128)==0)&(rem[:,ap]==0).all(axis=1)
    valid = np.mean(np.isfinite(diff),axis=0)>=.90
    ext = (~ap)&valid&(usual>0)&np.isfinite(usual)
    noise = scale(diff)
    noise[ap] = p['noise']
    ext &= np.isfinite(noise)&(noise>0)
    good &= np.isfinite(diff[:,ext]).all(axis=1)
    clean = diff[good][:,ap]
    outside = (diff[good]+rem[good])[:,ext]
    rows = []
    for e in events.itertuples():
        i, = np.flatnonzero(p['cadence'][ids]==e.cadence)
        amp = e.amplitude
        temp = p['templates'][1-e.orbit%2]
        ratio = temp.sum()/p['source'].sum()
        frac = amp*ratio
        actual = diff[i]+rem[i]
        assert np.isfinite(actual[ext]).all()
        def stats(y,z,amplitude):
            core = (y-amplitude[:,None]*temp)/noise[ap]
            extra = (z-amplitude[:,None]*ratio*usual[ext])/noise[ext]
            inside = np.sum(core**2,axis=1)
            return dict(core=inside,extra=abs(extra).max(axis=1),total=inside+np.sum(extra**2,axis=1))
        obs = stats(actual[None,ap],actual[None,ext],np.array([amp]))
        fraction = np.where(rem[i,ap]>0,np.clip(rem[i,ap]/np.maximum(actual[ap],1.e-10),0.,1.),0.)
        for model,signal in [('star',p['source']*frac),('transit',amp*temp)]:
            for split,mask in [('full',(rem[i,ap]>0).astype(float)),('fraction',fraction)]:
                y = clean+signal
                z = outside+frac*usual[ext]
                m = measure(y-signal*mask,np.broadcast_to(signal*mask,clean.shape),
                            np.broadcast_to(temp,clean.shape),noise[ap])
                keep = m['good']
                r = dict(cadence=e.cadence,model=model,split=split,clean=len(clean),
                         selected=keep.sum(),other_pixels=ext.sum())
                for key,val in stats(y,z,m['amplitude']).items():
                    r[key] = obs[key][0]
                    r[key+'_larger'] = (val[keep]>=obs[key][0]).sum()
                    r[key+'_median'] = np.median(val[keep]) if keep.any() else np.nan
                rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT/'star_trials.csv',index=False,float_format='%.10g')
    print(df.round(3).to_string(index=False),flush=True)
    return xy[ap],clean,p


def library(files,hosts):
    samples,patches,rows = [],[],[]
    omit = pd.concat([pd.read_csv(ROOT/f'{stage}_events.csv') for stage in ['checkpoint','second']])
    for n,f in enumerate(files[files.kepid!=KIC].itertuples()):
        if n%50==0:
            print(n,'patches',len(samples),flush=True)
        _,a = read(hosts.loc[f.kepid],f)
        if a is None:
            continue
        idx = a['outside']
        flag = (a['quality'][idx]&128)!=0
        for cad in omit[omit.kepid==f.kepid].cadence:
            flag &= abs(a['cadence'][idx]-cad)>4
        idx = idx[flag]
        if not len(idx):
            continue
        xy,ap,diff,removed,_ = images(f,a,idx)
        peak = np.flatnonzero(ap)[removed[:,ap].argmax(axis=1)]
        loc = {tuple(x):j for j,x in enumerate(xy)}
        offsets = [(u,v) for v in [-1,0,1] for u in [-1,0,1]]
        count = 0
        for j,c in enumerate(peak):
            if removed[j,c]<=0:
                continue
            x,y = xy[c]
            ids = [loc.get((x+u,y+v),-1) for u,v in offsets]
            if min(ids)<0 or not np.isfinite(diff[j,ids]).all():
                continue
            samples.append(dict(kepid=f.kepid,quarter=f.quarter,cadence=a['cadence'][idx[j]],
                        channel=f.channel,x=x,y=y,peak=removed[j,c],corrected=(removed[j,ids]>0).sum()))
            patches.append(np.stack([diff[j,ids],removed[j,ids]]))
            count += 1
        rows.append(dict(kepid=f.kepid,quarter=f.quarter,flagged=len(idx),patches=count))
    pd.DataFrame(rows).to_csv(ROOT/'donors.csv',index=False)
    return pd.DataFrame(samples),np.stack(patches)


def transplant(xy,clean,p,samples,patch):
    rng = np.random.default_rng(814011)
    allrows = []
    limit = pd.read_csv(ROOT/'second_events.csv').query('kepid==@KIC').weak.max()
    best = []
    for method in ['measured','removed']:
        z = np.full(len(samples),-1.)
        position = np.full(len(z),-1)
        parity = np.full(len(z),-1)
        for k,pos in enumerate(xy):
            u,v = (xy-pos).T
            valid = np.maximum(abs(u),abs(v))<=1
            j = np.where(valid,u+1+3*(v+1),0)
            raw = patch[:,0,j]*valid
            rem = patch[:,1,j]*valid
            residue = raw if method=='measured' else clean[rng.integers(len(clean),size=len(samples))]
            for i,temp in enumerate(p['templates']):
                m = measure(residue,rem,np.broadcast_to(temp,residue.shape),p['noise'])
                take = m['good']&(m['weak']>z)
                z[take] = m['weak'][take]
                position[take],parity[take] = k,i
                allrows.append(dict(method=method,x=pos[0],y=pos[1],parity=i,trials=len(z),
                        passes=m['good'].sum(),stronger=(m['good']&(m['weak']>=limit)).sum()))
        keep = z>0
        hits = samples.loc[keep].copy()
        hits['method'] = method
        hits['weak'] = z[keep]
        hits['position'] = position[keep]
        hits['parity'] = parity[keep]
        hits['stronger'] = (hits.weak>=limit).astype(int)
        best.append(hits)
        print(method,len(z),len(hits),hits.stronger.sum(),flush=True)
    pd.DataFrame(allrows).to_csv(ROOT/'placements.csv',index=False)
    pd.concat(best).to_csv(ROOT/'mimics.csv',index=False,float_format='%.12g')


def run():
    hosts = pd.read_csv(ROOT/'hosts.csv').set_index('kepid',drop=False)
    files = pd.read_csv(ROOT.parent/'nightside/inputs.csv').query('status=="ok"')
    events = pd.read_csv(ROOT/'second_events.csv').query('kepid==@KIC')
    f = files[(files.kepid==KIC)&(files.quarter==6)].iloc[0]
    xy,clean,p = star(f,hosts.loc[KIC],events)
    samples,patch = library(files,hosts)
    transplant(xy,clean,p,samples,patch)


if __name__=='__main__':
    run()
