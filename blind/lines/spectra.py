"""Measure grouped line profiles without using the transit pixels to select lines."""
import gzip
import sys
import numpy as np
import pandas as pd
from fetch import ROOT, SCR, LISTS, cache, sha256

sys.path.insert(0,str(ROOT.parents[1]/'transitfront/outriders'))
from shadow import phase, blocked, PLANET, SPEED, VSINI, IMPACT, K, ORBIT, LD

C = 299792.458
GRID = np.arange(-30,30.01,.25)
VELOCITY = np.arange(-10,11)
CENTERS = np.arange(-2,2.01,.25)
V = [f"v{x:+d}" for x in VELOCITY]


def geometry(d):
    """Exposure-integrated continuum, velocity centroid and limb proxy."""
    orbit,dt = phase(d.bjd.to_numpy())
    u,w = np.polynomial.legendre.leggauss(15)
    angle = (dt[:,None] + d.exposure.to_numpy()[:,None]/120*u)*SPEED
    x,y = ORBIT*np.sin(angle), IMPACT*np.cos(angle)
    depth,moment = blocked(x,y,PLANET,LD['HARPS'],order=48)
    flux = depth@w/2
    norm = np.where(flux>0,flux,1.)
    # Use the projected stellar radius at the blocked-light photocenter
    # as a smooth approximation to the limb angle of a finite patch.
    cx = (moment@w/2)/norm
    z = np.hypot(x,y)
    radial = blocked(z,np.zeros_like(z),PLANET,LD['HARPS'],order=48)[1]
    cy = ((radial*y/z)@w/2)/norm
    mu = np.where(flux>0,np.sqrt(np.clip(1-cx*cx-cy*cy,0,1)),0.)
    return d.assign(orbit=orbit,minutes=dt,depth=flux,velocity=VSINI*cx/1000,mu=mu,
                    stellar=-2.2-K*np.sin(dt*SPEED)/1000)


def transitions():
    sets = []
    for name,digest in LISTS.items():
        path = SCR/name
        assert sha256(path.read_bytes()).hexdigest()==digest
        d = pd.read_csv(path)
        sets.append(d[d.species.isin([26.] if name=='iron.csv' else [22.,28.])])
    d = pd.concat(sets).sort_values('wavelength')
    keep = d.wavelength.between(5000,6800)
    for lo,hi in [(5295,5345),(5863,5965),(6260,6340),(6450,6615)]:
        keep &= ~d.wavelength.between(lo,hi)
    return d.loc[keep,['wavelength','species']].drop_duplicates().reset_index(drop=True)


def read(row,lines):
    grid = lines.wavelength.to_numpy()[:,None]*(1+row.stellar/C)*(1+GRID/C)
    with np.load(cache(row.id)) as d:
        wave = d['WAVE_AIR']
        idx = np.searchsorted(wave,grid)
        assert idx.min()>0 and idx.max()<len(wave)
        q = d['QUAL']
        f,e = d['FLUX'],d['ERR']
        good = (q==0)&(f>0)&(e>0)&np.isfinite(f+e)
        ok = (good[idx]&good[idx-1]).all(axis=1)
        assert np.allclose(f,d['FLUX_CAL_SKYSUB'],equal_nan=True,atol=0.)
        # The alternate uncorrected product is only a diagnostic.
        out = np.stack([np.interp(grid,wave,t) for t in (f,d['FLUX_CAL'])])
        return np.where(ok[None,:,None],out,np.nan)


def sample(cube,centers):
    # Interpolate a straight line between the upper quartiles in both flanks.
    left = np.arange(-25,-13.99,.25)
    windows = np.r_[left,-left,VELOCITY]
    i = np.arange(cube.shape[1])[:,None]
    j = np.rint((windows+centers[:,None]-GRID[0])/.25).astype(int)
    a = cube[:,i,j]
    lo,hi = np.quantile(a[:,:,:len(left)],.75,axis=2),np.quantile(a[:,:,len(left):2*len(left)],.75,axis=2)
    cont = (hi+lo)[:,:,None]/2+(hi-lo)[:,:,None]*(VELOCITY/39)
    return 1-a[:,:,-len(V):]/cont


def save(d,name):
    text = d.to_csv(index=False,float_format='%.13g')
    if name.endswith('.gz'):
        (ROOT/name).write_bytes(gzip.compress(text.encode(),mtime=0))
    else:
        (ROOT/name).write_text(text)


def run():
    cat = pd.read_csv(ROOT/'manifest.csv')
    d = geometry(cat[cat.accepted].reset_index(names='exp'))
    save(d[['exp','night','orbit','minutes','depth','velocity','mu','stellar','airmass','snr']], 'exposures.csv')
    lines = transitions()
    data = np.stack([read(r,lines) for r in d.itertuples()],axis=1)
    records,estimates = [],[]
    ok = np.isfinite(data[0]).all(axis=(0,2))
    print(len(lines),'lines in range,',ok.sum(),'with complete pixel support')
    lines['coverage'] = ok
    lines['element'] = lines.species.map({26.:'Fe',22.:'Ti',28.:'Ni'})
    # Center each night from the median exterior spectrum only.
    valid = ok.copy()
    for night in [11,31]:
        side = d.night.to_numpy()==night
        outer = (d.depth==0).to_numpy()[side]
        assert outer.sum()>=10 and (~outer).sum()>=10
        profiles = data[0,side]
        mean = np.median(profiles[outer],axis=0)
        search = (np.abs(GRID)<=2)
        shift = CENTERS[np.argmin(mean[:,search],axis=1)]
        lines[f'center_{night}'] = shift
        for key,cube in zip(['sky','raw'],data[:,side]):
            a = sample(cube,shift)
            if key=='sky':
                base = a[outer].mean(axis=0)
                depth = base[:,10]
                edge = np.abs(base[:,np.abs(VELOCITY)>=8]).mean(axis=1)
                lines[f'depth_{night}'] = depth
                lines[f'edge_{night}'] = edge
                valid &= (depth>=.1)&(depth<=.9)&(edge<=.30*depth)
            estimates.append((night,key,d.loc[side,'exp'].values,a))
    lines['selected'] = valid
    lines.index.name='line'
    save(lines.reset_index(),'lines.csv')
    print(lines[valid].groupby('element').size())
    for night,key,exp,a in estimates:
        for element,sub in lines[valid].groupby('element'):
            profiles = a[:,sub.index]
            center = profiles.mean(axis=1)
            assert np.isfinite(center).all()
            rec = pd.DataFrame(center,columns=V)
            records.append(rec.assign(product=key,night=night,exp=exp,element=element,n=len(sub)))
    save(pd.concat(records),'profiles.csv')
    # Preserve the individual line estimates for alternative masks.
    series = []
    for n,key,exp,a in estimates:
        if key!='sky':
            continue
        i,j = np.nonzero(np.broadcast_to(valid,a.shape[:2]))
        series.append(pd.DataFrame(a[i,j],columns=V).assign(line=j,exp=exp[i]))
    save(pd.concat(series),'individual.csv.gz')
    print(d.groupby('night').size())


if __name__=='__main__':
    run()
