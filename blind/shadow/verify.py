"""Audit saved products by direct regression and explicit injected images.

No dependency on the reduction, geometry or scoring modules. This checks
the arithmetic independently, not the underlying stellar PSF subtraction.
"""
from pathlib import Path
from itertools import permutations
import hashlib
import numpy as np
import pandas as pd
from scipy.linalg import block_diag
from scipy.ndimage import gaussian_filter
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.io import fits

HERE = Path(__file__).resolve().parent
ALL = list(permutations(range(6)))


def check_images():
    d = pd.read_csv(HERE/'images.csv')
    files = [HERE/'scratch'/name for name in d.name]
    if not any(f.exists() for f in files):
        print('Raw STIS files absent, checking reduced products only.')
        return
    assert len(files)==30
    for p,row in zip(files,d.itertuples()):
        assert hashlib.sha256(p.read_bytes()).hexdigest()==row.sha256
        with fits.open(p) as f:
            assert f[0].header['TARGNAME']==row.target
            assert f[0].header['APERTURE']=='50CORON'
            assert f[0].header['PROPAPER']=='WEDGEA1.0'
            assert f[0].header['TEXPTIME']==row.exptime
            assert f['DQ'].data.shape==f['SCI'].data.shape
    print('All 30 STIS hashes and headers verified.')


def track(anchor,x,y):
    # Evaluate the offset directly from Earth XYZ and the tangent basis.
    log = pd.read_csv(HERE/'alignment.csv')
    times = Time(np.r_[Time('2023-06-15').mjd,log.mjd],format='mjd',scale='utc')
    a,d = np.deg2rad([184.77628126563,16.54763427596])
    ex,ey,ez = get_body_barycentric('earth',times).xyz.to_value('au')
    dt = times.tdb.jyear-times[0].tdb.jyear
    u = -ex*np.sin(a)+ey*np.cos(a)
    v = ez*np.cos(d)-np.sin(d)*(ex*np.cos(a)+ey*np.sin(a))
    e = (-1.7+anchor[0]+.17468330451425*dt+.036403792145*(u-u[0]))[1:]
    n = (-3.2+anchor[1]+.14902130663170*dt+.036403792145*(v-v[0]))[1:]
    np.testing.assert_allclose(np.array([e,n]),log[['east','north']].to_numpy().T,atol=2e-10,rtol=0.)
    e,n = np.array([e,n]).reshape(2,6,4).mean(axis=-1)
    pa = np.deg2rad(153.2)
    a,b = x+e[:,None,None],y+n[:,None,None]
    minor = a*np.cos(pa)-b*np.sin(pa)
    r = 27.47*np.sqrt(a*a+b*b+(minor*np.tan(np.deg2rad(19.3)))**2)
    np.testing.assert_allclose(r[:,20,20],pd.read_csv(HERE/'track.csv').au,atol=1e-6)
    return r,(x*n[:2].sum()<=y*e[:2].sum())


class Fit:
    def __init__(self,x,y,keep,ref,dates):
        self.keep = keep
        dy,dx = np.gradient(ref)
        m = np.stack([np.ones_like(x),x,y,ref,dx,dy],axis=-1)[keep]
        self.base = block_diag(m,m)
        self.dates = dates

    def delta(self,cube):
        return (cube[list(self.dates)][:,self.keep]-cube[:2,self.keep].mean(axis=0)).ravel()

    def solve(self,images,model):
        x,y = self.delta(model),-self.delta(images)
        return np.linalg.lstsq(np.column_stack([self.base,x]),y,rcond=None)[0][-1]

    def error(self,images,model,slope):
        y = -self.delta(images)-slope*self.delta(model)
        return np.linalg.lstsq(self.base,y,rcond=None)[1][0]


def main():
    check_images()
    raw = np.load(HERE/'stamps.npz')
    cube = raw['rolls'].astype(float)
    x,y = raw['x'],raw['y']
    radius,east = track(raw['anchor'],x,y)
    median = np.nanmedian(cube,axis=1)
    # Pair sums are valid where one or both members survive.
    pairs = []
    for i in [0,1]:
        im = cube[:,i::2]
        count = np.isfinite(im).sum(axis=1)
        pairs.append(np.where(count>0,np.nansum(im,axis=1)/np.maximum(1,count),np.nan))
    ref = gaussian_filter((median[0]+median[1])/2,.8).clip(min=0)
    mask = (x*x+y*y<=.9**2+1e-15)&np.isfinite(pairs).all(axis=(0,1))
    assert mask.sum()==994
    train,test = Fit(x,y,mask&~east,ref,(2,3)),Fit(x,y,mask&east,ref,(4,5))
    for row in pd.read_csv(HERE/'results.csv').itertuples():
        sigma = row.width_au/(2*np.sqrt(2*np.log(2)))
        model = ref*np.exp(-.5*((radius-row.center_au)/sigma)**2)
        b = train.solve(median,model)
        a,c = [test.solve(pair,model) for pair in pairs]
        gain = 1-test.error(median,model,b)/test.error(median,model,0)
        scores = np.array([test.solve(median,model[list(p)]) for p in ALL])
        q99 = np.quantile(scores,.99)
        norm = test.error(model,model,0)
        retained = norm/np.sum(test.delta(model)**2)
        ratio = .1*np.sqrt(norm/test.error(median,model,0))
        np.testing.assert_allclose([retained,ratio],
            [row.squared_template_retained,row.rms_10pct_over_residual],atol=1.e-8)
        np.testing.assert_allclose([b,scores[0],a,c,gain,q99],
            [row.train,row.validation,row.split_14,row.split_25,row.sse_gain,row.date_q99],
            atol=3e-8,rtol=0.)
        assert np.count_nonzero(scores>=scores[0]-1e-9)==row.ge
        assert (min(b,scores[0],a,c,gain,scores[0]-q99)>0)==row.passes
        if row.model=='narrow':
            narrow,threshold = model,q99
    print('Independent fit agrees for all 4 models and date orderings.')
    for row in pd.read_csv(HERE/'recovery.csv').itertuples():
        cnt = ok = 0
        for perm in ALL:
            obs = median[list(perm)]-row.peak*narrow
            slope = test.solve(obs,narrow)
            if slope<=threshold:
                continue
            cnt += 1
            tr = train.solve(obs,narrow)
            if tr<=0 or test.error(obs,narrow,tr)>=test.error(obs,narrow,0):
                continue
            if min(test.solve(pair[list(perm)]-row.peak*narrow,narrow) for pair in pairs)>0:
                ok += 1
        assert cnt==row.threshold_only and ok==row.all_pass
    print('Explicit injections agree for every trial level, 720 orderings each.')


if __name__=='__main__':
    main()
