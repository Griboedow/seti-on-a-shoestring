"""A four-image fit using public channel calibrations, with a fifth image held out."""
import hashlib
import time

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from scipy.spatial import Delaunay

from calibration import ROOT, CACHE, name
from joint import stack, recorded, targets, path, SQUARE


def profile(m,o,detector):
    file = CACHE/name(m,o)
    df = pd.read_csv(ROOT/'calibration.csv')
    r = df[(df.module==m)&(df.output==o)].iloc[0]
    assert hashlib.sha256(file.read_bytes()).hexdigest()==r.sha256
    with fits.open(file) as h:
        locs = np.array([[a.header[f'CRVAL{n}P']+.01 for n in (1,2)] for a in h[1:]])
        mesh = Delaunay(locs)
        k = mesh.find_simplex(detector)
        assert k>=0
        bc = mesh.transform[k,:2] @ (detector-mesh.transform[k,2])
        weights = np.r_[bc,1-bc.sum()]
        assert min(weights)>-1.e-6
        plane = sum(h[1+i].data.astype(float)*w for i,w in zip(mesh.simplices[k],weights))
        assert np.isfinite(plane).all() and plane.ndim==2
        plane = plane.clip(min=0)
        return plane*2500/plane.sum()


def evaluate(plane,xy,center):
    d = (xy-center[...,None,:])*50.
    return map_coordinates(plane,[d[...,1]+(plane.shape[0]-1)/2,d[...,0]+(plane.shape[1]-1)/2],
                           order=1,mode='constant',cval=0.,prefilter=False)


def attach(p):
    row = p['row']
    with fits.open(path(row['kepid'],row['quarter'])) as h:
        hdr = h[2].header
        origin = p['origin']
        loc = origin+[hdr[f'CRVAL{i}P']+1-hdr[f'CRPIX{i}P'] for i in [1,2]]
        plane = profile(h[0].header['MODULE'],h[0].header['OUTPUT'],loc)
        x,y = p['xy_all'].astype(int).T
        a = h[1].data
        median = np.nanmedian(a['FLUX'][:,y,x],axis=0)
        crowd = h[1].header.get('CROWDSAP',np.nan)
    p['plane'] = plane
    scale = np.linalg.norm(median)
    nominal = origin+np.median(p['motion'],axis=0)

    def delta(v):
        model = evaluate(plane,p['xy_all'],nominal+v[:2])
        return v[2]*model-median/scale

    sol = least_squares(delta,[0.,0.,1.],bounds=([-.7,-.7,0.],[.7,.7,50.]))
    assert sol.success
    p['shift'] = sol.x[:2]
    return dict(kepid=row['kepid'],quarter=row['quarter'],channel=row['channel'],
                crowd=crowd,dx=sol.x[0],dy=sol.x[1],relative_error=np.linalg.norm(sol.fun),
                stellar_flux=sol.x[2]*scale)


def light(p,idx,sky,shifted,outer=False):
    """Paired trial coordinates or a common grid of directions."""
    center = p['origin']+p['motion'][idx]+(p['shift'] if shifted else 0.)
    offset = sky @ p['inverse'].T
    if outer:
        return evaluate(p['plane'],p['xy'],center[:,None,:]+offset)
    return evaluate(p['plane'],p['xy_all'],center+offset)


def fit(records,grid,idx,images,shifted=False,vary=False):
    """Fit exterior pixels from first four records only. Re-evaluate the fifth unchanged."""
    n = len(idx)
    mask = np.ones((n,len(grid)),bool)
    numerator,denom = [],[]
    for k,(p,_,_) in enumerate(records[:4]):
        lim = p['optimal_offset']
        w = light(p,idx[:,k],grid,shifted,outer=True)
        mask &= w.sum(axis=2)>=.30
        w /= p['scales'][:lim]
        numerator.append(np.einsum('tgp,tp->tg',w,images[k][:,:lim]/p['scales'][:lim]))
        denom.append(np.einsum('tgp,tgp->tg',w,w))
    a,b = np.stack(numerator),np.stack(denom)
    if not vary:
        a,b = a.sum(0,keepdims=True),b.sum(0,keepdims=True)
    improvement = (np.maximum(a,0)**2/np.maximum(b,1e-18)).sum(0)
    fallback = ~mask.any(axis=1)
    mask[fallback] = True
    j = np.argmax(np.where(mask,improvement,-np.inf),axis=1)
    sky = grid[j]
    amp = (a/np.maximum(b,1e-18))[:,np.arange(n),j].T.clip(min=0)
    amp = np.broadcast_to(amp,(n,4))
    out = dict(east=sky[:,0],north=sky[:,1],edge=(abs(SQUARE[j]).max(axis=1)>2.39).astype(int),
               fallback=fallback.astype(int),amplitude=amp.mean(1))
    loss,worst,inner,obs = np.zeros((4,n))
    pixels = []
    for k,(p,_,_) in enumerate(records):
        lim = p['optimal_offset']
        # The fifth event gets no free parameter even in the variable-flux stress test.
        v = amp[:,k] if k<4 else amp.mean(1)
        w = light(p,idx[:,k],sky,shifted)
        expected = v[:,None]*w
        residual = (images[k]-expected)/p['scales']
        out[f'fraction{k}'] = w.sum(1)
        out[f'flux{k}'] = v
        if k<4:
            loss += (residual[:,:lim]**2).sum(1)
            worst = np.maximum(worst,abs(residual[:,:lim]).max(1))
            iw = expected[:,lim:]/p['scales'][lim:]
            inner += (iw*iw).sum(1)
            obs += (iw*images[k][:,lim:]/p['scales'][lim:]).sum(1)
        else:
            out['fifth'] = (residual**2).sum(1)
            out['max_fifth'] = abs(residual).max(1)
        if n==1:
            for l,(x,y) in enumerate(p['xy_all']):
                outpix = l<lim
                pixels.append(dict(quarter=p['row']['quarter'],cadence=p['cadence'][idx[0,k]],
                         x=x,y=y,optimal=int(not outpix),actual=images[k][0,l],predicted=expected[0,l],
                         scale=p['scales'][l],residual=residual[0,l],
                         raw=p['raw'][idx[0,k],l] if outpix else np.nan,
                         raw_noise=p['raw_noise'][l] if outpix else np.nan,
                         removed=p['removed'][idx[0,k],l] if outpix else np.nan))
    out.update(loss=loss,worst=worst,expected=np.sqrt(inner),measured=obs/np.sqrt(inner),
               discrepancy=(obs-inner)/np.sqrt(inner))
    return pd.DataFrame(out),pixels


def simulate(records,grid,source,rng,trials=2048):
    sky = np.array([source.east,source.north])
    all_idx = np.array([rng.choice(np.flatnonzero(p['usable'] & (np.arange(len(p['usable']))!=j)),trials)
                        for p,j,d in records]).T
    out = []
    for start in range(0,trials,16):
        ix = all_idx[start:start+16]
        image = []
        for k,(p,_,_) in enumerate(records):
            i = ix[:,k]
            image.append(p['data'][i]+source.amplitude*light(p,i,sky,False))
        trial,_ = fit(records,grid,ix,image)
        out.append(trial)
        if start%256==0:
            print(start,trials,time.strftime('%T'),flush=True)
    return pd.concat(out,ignore_index=True)


def run():
    rows,pixels,stars,tests = [],[],[],[]
    for t in targets().itertuples():
        grid = SQUARE+[t.east,t.north]
        records = recorded(t,stack(t))
        if t.kepid==6849046:
            info = pd.read_csv(ROOT/'extra_files.csv').query('kepid==6849046 and quarter==15')
            p = stack(t,info)[15]
            i, = np.flatnonzero(p['cadence']==66559)
            assert p['usable'][i]
            records.append((p,i,p['data'][i]))
        for p,_,_ in records:
            stars.append(attach(p))
        print(pd.DataFrame(stars).round(4).to_string(index=False),flush=True)
        indices = np.array([[i for p,i,d in records]])
        images = [d[None] for p,i,d in records]
        variants = []
        for tag in ['native','offset','variable']:
            data,px = fit(records,grid,indices,images,tag=='offset',tag=='variable')
            variants.append(data.assign(kepid=t.kepid,model=tag))
            pixels.extend(dict(kepid=t.kepid,model=tag,**r) for r in px)
        data = pd.concat(variants,ignore_index=True)
        print(data.round(3).to_string(index=False),flush=True)
        rows.append(data)
        tests.append(simulate(records,grid,data.iloc[0],np.random.default_rng([7123,t.kepid])).assign(kepid=t.kepid))
    for label,table in [('stars',pd.DataFrame(stars)),('pixels',pd.DataFrame(pixels)),
                        ('fit',pd.concat(rows)),('trials',pd.concat(tests))]:
        ext = '.csv.gz' if label=='trials' else '.csv'
        kwargs = dict(compression={'method':'gzip','mtime':0}) if label=='trials' else {}
        table.to_csv(ROOT/f'prf_{label}{ext}',index=False,float_format='%.10g',**kwargs)


if __name__=='__main__':
    run()
