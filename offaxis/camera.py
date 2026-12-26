"""Kepler DR25 off-aperture residuals and compact image fits."""
import hashlib
from pathlib import Path
import sys
import warnings

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.special import ndtr

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'dropped'))
from acquire import path, fetch

OMIT = {5796675: [11949,25600],6046540: [22206],6291653: [31248]}
GRID = np.stack(np.meshgrid(np.arange(-9,10),np.arange(-9,10)),axis=-1).reshape(-1,2)/10.
COLUMNS = ['kepid','quarter','channel','roll','sign','cadence','dx','dy','east','north',
           'amplitude','score','cosine','residual','coverage','restored','removed']


def fields(late):
    data = pd.read_csv(ROOT/'fields.csv')
    return data[(data.status=='ok') & (((data.quarter-2)%4>=2)==late)]


def restore(late):
    for entry in fields(late).itertuples():
        r = fetch(entry.kepid,entry.quarter)
        if r['status'] != 'ok' or r['sha256'] != entry.sha256:
            raise OSError(f'Unable to restore {entry.kepid} Q{entry.quarter}')


def integral(d, sigma):
    return ndtr((d+.5)/sigma)-ndtr((d-.5)/sigma)


def image(xy, centers, sx=.5, sy=.5):
    x,y = np.moveaxis(xy[None,:,:]-centers[:,None,:],-1,0)
    return (.88*integral(x,sx)*integral(y,sy)
            + .12*integral(x,1.3)*integral(y,1.3))


def neighbors(cadence, valid, flux):
    """Fixed cadence offsets. A gap cannot be silently bridged by an index step."""
    ids = np.flatnonzero(valid)
    keep = np.ones(len(ids),bool)
    sides = []
    for sign in (-1,1):
        wanted = cadence[ids,None] + sign*np.arange(1,5)
        js = np.searchsorted(cadence,wanted).clip(max=len(cadence)-1)
        good = valid[js] & (cadence[js]==wanted)
        keep &= (good.sum(axis=1)>=3) & good[:,0]
        sides.append((js,good))
    centers = ids[keep]
    baselines = [np.nanmedian(np.where(good[keep,:,None],flux[js[keep]],np.nan),axis=1)
                 for js,good in sides]
    return centers, (baselines[0]+baselines[1])/2.


def read(info):
    file = path(info.kepid, info.quarter)
    if hashlib.sha256(file.read_bytes()).hexdigest() != info.sha256:
        raise ValueError(f'Checksum failed for {file}')
    row = dict(kepid=info.kepid,quarter=info.quarter,channel=int(info.channel),
               roll=(info.quarter-2)%4)
    with fits.open(file) as h:
        assert h[0].header['KEPLERID']==info.kepid and h[0].header['QUARTER']==info.quarter
        mask = ((h[2].data & 1)!=0) & ((h[2].data & 2)==0)
        row.update(pixels=mask.sum())
        if row['pixels'] < 5:
            return dict(row,status='area'),None
        y,x = np.where(mask)
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore',category=FITSFixedWarning)
            w = WCS(h[2].header)
        # Tangent-plane offset east and north from the reference sky position.
        origin = w.wcs.crpix-1.
        to_sky = w.pixel_scale_matrix*3600
        assert np.allclose(w.wcs.crval,[h[0].header[k] for k in ('RA_OBJ','DEC_OBJ')],atol=2e-5)
        a = h[1].data
        c = a['CADENCENO'].astype(int)
        q = a['QUALITY'].astype(int)
        motion = np.column_stack((a['POS_CORR1'],a['POS_CORR2'])).astype(float)
        f, e, removed = (a[k][:,mask].astype(float) for k in ('FLUX','FLUX_ERR','COSMIC_RAYS'))
        valid = np.isfinite(a['TIME']) & ((q & ~(128 | 16 | 2048))==0)
    valid &= np.all(np.isfinite(motion),axis=1)
    valid &= np.all(np.isfinite(f) & np.isfinite(e) & (e>0),axis=1)
    for skip in OMIT.get(info.kepid,[]):
        valid &= abs(c-skip)>4
    ids, baseline = neighbors(c,valid,f)
    row.update(n=len(ids))
    if len(ids)<500:
        return dict(row,status='coverage'), None
    diff = f[ids]-baseline
    noise = np.maximum(1.4826*np.median(abs(diff-np.median(diff,axis=0)),axis=0),np.median(e[ids],axis=0))
    data = dict(xy=np.column_stack((x,y)),origin=origin,to_sky=to_sky,motion=motion[ids],
                clean=diff,removed=np.nan_to_num(removed[ids]),cadence=c[ids],noise=noise,
                before=f[ids-1]-baseline,after=f[ids+1]-baseline)
    row.update(status='ok',noise=np.median(noise),area=len(x)*abs(np.linalg.det(to_sky)))
    return row,data


def triggers(s,xy):
    i = np.arange(len(s))
    peak = np.argmax(s,axis=1)
    bright = s[i,peak] >= 6
    # Compare one scatter-normalized peak with adjacent pixels.
    k = np.flatnonzero(bright)
    delta = xy[None]-xy[peak[k],None]
    r2 = np.sum(delta**2,axis=2)
    bright[k] &= np.any((r2>0) & (r2<=2) & (s[k]>=3),axis=1)
    return peak,bright


class Fits:
    def __init__(self,data):
        self.p = data
        self.cache = {}

    def bank(self,j):
        if j not in self.cache:
            centers = self.p['xy'][j]+GRID
            m = image(self.p['xy'],centers)
            cover = m.sum(axis=1)
            use = (cover>=.55) & (m.max(axis=1)<=.88*cover)
            m = m[use]/self.p['noise']
            norm = np.linalg.norm(m,axis=1)
            self.cache[j] = centers[use],m/norm[:,None],norm,cover[use]
        return self.cache[j]

    def search(self,row,sign=1,idx=None,added=0.):
        """For injections, only central removed charge changes."""
        p = self.p
        if idx is None:
            idx = np.arange(len(p['clean']))
        removed = p['removed'][idx]+added
        clean = p['clean'][idx]*sign
        f = clean + sign*removed
        s = f/p['noise']
        peak,bright = triggers(s,p['xy'])
        j = np.flatnonzero(bright)
        stats = dict(triggers=len(j))
        steady = np.maximum(p['before'][idx[j],peak[j]]*sign,p['after'][idx[j],peak[j]]*sign)
        j = j[steady < .4*f[j,peak[j]]]
        stats['isolated'] = len(j)
        hits = {}
        for k in np.unique(peak[j]):
            ix = j[peak[j]==k]
            pos,templates,norm,cover = self.bank(k)
            if not len(pos):
                continue
            scores = s[ix]@templates.T
            best = scores.argmax(axis=1)
            strength = scores[np.arange(len(ix)),best]
            cos = strength/np.linalg.norm(s[ix],axis=1)
            dev = abs(s[ix]-strength[:,None]*templates[best]).max(axis=1)
            chosen = (strength>=10) & (cos>=.8) & (dev<=np.maximum(5,.18*strength))
            for z in np.flatnonzero(chosen):
                i, b = ix[z],best[z]
                xy = pos[b]-p['motion'][idx[i]]-p['origin']
                east,north = p['to_sky'] @ xy
                if not 6 <= np.hypot(east,north) <= 24:
                    continue
                _,passed = triggers(clean[i:i+1]/p['noise'],p['xy'])
                hits[i] = dict(**{k:row[k] for k in COLUMNS[:4]},sign=sign,
                               cadence=p['cadence'][idx[i]],east=east,north=north,dx=xy[0],dy=xy[1],
                               score=strength[z],cosine=cos[z],residual=dev[z],coverage=cover[b],
                               amplitude=strength[z]/norm[b],restored=int(not passed[0]),
                               removed=(removed[i]!=0).sum())
        stats.update(hits=len(hits),restored=sum(e['restored'] for e in hits.values()))
        return hits,stats


def main(late):
    rows,events = [],[]
    for i,info in enumerate(fields(late).itertuples()):
        row,p = read(info)
        rows.append(row)
        if p is None:
            continue
        fits = Fits(p)
        for label,sign in [('up',1),('down',-1)]:
            found,stats = fits.search(row,sign)
            events.extend(found.values())
            row.update({label+'_'+k:v for k,v in stats.items()})
        if i%50==0:
            print(i, 'stamps',len(events),'images',flush=True)
    stage = 'late' if late else 'early'
    table = pd.DataFrame(rows)
    out = pd.DataFrame(events,columns=COLUMNS)
    table.to_csv(ROOT/f'{stage}_coverage.csv',index=False,float_format='%.10g')
    out.to_csv(ROOT/f'{stage}_images.csv.gz',index=False,float_format='%.12g',
               compression=dict(method='gzip',mtime=0))
    print(table.status.value_counts())
    print(table.filter(regex='^n$|up_|down_').sum())


if __name__ == '__main__':
    later = '--late' in sys.argv
    if '--restore' in sys.argv:
        restore(later)
    main(later)
