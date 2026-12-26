"""One sky location in four images, with spill into the stellar aperture withheld."""
import sys
import warnings

import numpy as np
import pandas as pd
from astropy.io import fits

from camera import ROOT, fields, path, read, integral, neighbors, OMIT

SQUARE = np.stack(np.meshgrid(np.arange(-24,25),np.arange(-24,25)),axis=-1).reshape(-1,2)/10.
MODELS = [('round',.50,.50,False),('vary',.50,.50,True),
          ('narrow',.40,.40,False),('elongated',.44,.65,False)]


def targets():
    forecasts = pd.read_csv(ROOT/'validation.csv')
    return forecasts[(forecasts.frame=='sky') & (forecasts.repeated==1)]


def stack(t, info=None):
    if info is None:
        info = pd.concat([fields(False),fields(True)]).query('kepid == @t.kepid')
    frames = {}
    for entry in info.itertuples():
        row,p = read(entry)
        if p is None:
            continue
        with fits.open(path(entry.kepid,entry.quarter)) as h:
            a = h[1].data
            ap = (h[2].data & 2)!=0
            outside = ((h[2].data & 1)!=0)&(~ap)
            y,x = np.where(ap)
            c = a['CADENCENO'].astype(int)
            q = a['QUALITY'].astype(int)
            valid = np.isfinite(a['TIME']) & ((q & ~(128 | 16 | 2048))==0)
            valid &= np.isfinite(a['POS_CORR1']) & np.isfinite(a['POS_CORR2'])
            for skip in OMIT.get(entry.kepid,[]):
                valid &= abs(c-skip)>4
            f, e, removed = (a[k][:,ap].astype(float) for k in ('FLUX','FLUX_ERR','COSMIC_RAYS'))
            for key in ['FLUX','FLUX_ERR']:
                valid &= np.all(np.isfinite(a[key][:,outside]),axis=1)
            valid &= np.all(a['FLUX_ERR'][:,outside]>0,axis=1)
            raw = a['RAW_CNTS'][:,outside].astype(float)
        raw[raw == -1] = np.nan
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', 'All-NaN slice encountered')
            ids,baseline = neighbors(c,valid,f)
            ri,base = neighbors(c,valid,raw)
        assert np.array_equal(c[ids],p['cadence']) and np.array_equal(ids,ri)
        raw = raw[ids]-base
        mad = lambda d: 1.4826*np.nanmedian(abs(d-np.nanmedian(d,axis=0)),axis=0)
        diff = f[ids]-baseline
        noise = np.maximum(mad(diff),np.nanmedian(e[ids],axis=0))
        data = np.column_stack((p['clean']+p['removed'],diff+np.nan_to_num(removed[ids])))
        usable = np.isfinite(data).all(axis=1)
        p.update(row=row,inverse=np.linalg.inv(p['to_sky']),data=data,
                 xy_all=np.vstack((p['xy'],np.column_stack((x,y)))),
                 scales=np.r_[p['noise'],noise],raw=raw,raw_noise=mad(raw),usable=usable,
                 optimal_offset=len(p['noise']))
        assert np.all(np.isfinite(p['scales'])) and np.all(p['scales']>0)
        frames[entry.quarter] = p
    return frames


def recorded(t,frames):
    out=[]
    for j in range(4):
        cad = int(getattr(t,f'cad{j}'))
        matches = [(p,i) for p in frames.values() for i in np.flatnonzero(p['cadence']==cad)]
        assert len(matches)==1
        p,i = matches[0]
        assert p['usable'][i] and p['row']['roll']==j
        out.append((p,i,p['data'][i]))
    return out


def footprint(xy,center,sx,sy,wing=.12):
    x,y = np.moveaxis(xy[None,:,:]-center[:,None,:],-1,0)
    return ((1-wing)*integral(x,sx)*integral(y,sy)+wing*integral(x,1.30)*integral(y,1.30))


def centers(p,idx,sky):
    return sky @ p['inverse'].T + p['origin'] + p['motion'][idx]


def fit(frames, forecast, model, pixels=False):
    """Minimize the exterior residual sum of squares. Evaluate the held-out prediction."""
    label,sx,sy,variable = model
    grid = forecast+SQUARE
    usable = np.ones(len(grid),bool)
    numerator,denominator,models = [],[],[]
    for p,i,d in frames:
        lim = p['optimal_offset']
        w = footprint(p['xy_all'][:lim],centers(p,i,grid),sx,sy)
        usable &= w.sum(axis=1)>=.3
        w /= p['scales'][:lim]
        numerator.append(w @ (d[:lim]/p['scales'][:lim]))
        denominator.append(np.einsum('ij,ij->i',w,w))
        models.append(w)
    if not usable.any():
        return None,None
    num,den = np.array(numerator),np.array(denominator)
    if not variable:
        num,den = num.sum(axis=0,keepdims=True),den.sum(axis=0,keepdims=True)
    improvement = (num.clip(min=0)**2/den.clip(min=1e-20)).sum(axis=0)
    best = int(np.argmax(np.where(usable,improvement,-np.inf)))
    solution = grid[best]
    amplitudes = np.broadcast_to(np.maximum(0,num[:,best]/den[:,best]),(4,))
    result = dict(model=label,east=solution[0],north=solution[1],edge=int(np.max(abs(SQUARE[best]))>=2.4))
    details = []
    norm,proj,loss,largest,ne = 0.,0.,0.,0.,0
    for j,((p,i,d),amp) in enumerate(zip(frames,amplitudes)):
        result[f'flux{j}'] = amp
        lim = p['optimal_offset']
        predicted = amp*footprint(p['xy_all'],centers(p,i,solution[None]),sx,sy)[0]
        residual = (d-predicted)/p['scales']
        ne += lim
        loss += np.sum(residual[:lim]**2)
        largest = max(largest,abs(residual[:lim]).max())
        w = predicted[lim:]/p['scales'][lim:]
        norm += w@w
        proj += w @ (d[lim:]/p['scales'][lim:])
        if pixels:
            for k,(x,y) in enumerate(p['xy_all']):
                out = k < lim
                details.append(dict(kepid=p['row']['kepid'],quarter=p['row']['quarter'],roll=j,
                    cadence=p['cadence'][i],x=x,y=y,optimal=int(not out),actual=d[k],
                    predicted=predicted[k],noise=p['scales'][k],residual=residual[k],
                    raw=p['raw'][i,k] if out else np.nan,
                    raw_scale=p['raw_noise'][k] if out else np.nan,
                    removed=p['removed'][i,k] if out else np.nan))
    result.update(n=ne,loss=loss,worst=largest,expected=np.sqrt(norm),
                  measured=proj/np.sqrt(norm) if norm else np.nan,
                  discrepancy=(proj-norm)/np.sqrt(norm) if norm else np.nan)
    return result,details


def diagnose():
    rows,details = [],[]
    catalog = pd.concat([pd.read_csv(ROOT/f'{s}_images.csv.gz') for s in ('early','late')])
    controls = []
    for t in targets().itertuples():
        frames = stack(t)
        data = recorded(t,frames)
        for model in MODELS:
            r,px = fit(data,np.array([t.east,t.north]),model,pixels=model[0]=='round')
            rows.append(dict(kepid=t.kepid,**r))
            details.extend(px)
        for p,i,d in data:
            cad = p['cadence'][i]
            other = catalog[(catalog.kepid!=t.kepid)&(catalog.cadence==cad)]
            sky = p['to_sky'] @ np.array([1.,0.])
            controls.append(dict(kepid=t.kepid,cadence=cad,roll=p['row']['roll'],
                 channel=p['row']['channel'],angle=np.degrees(np.arctan2(sky[1],sky[0])),
                 same_time=len(other),same_channel=(other.channel==p['row']['channel']).sum(),
                 raw3=np.sum(p['raw'][i]>3*p['raw_noise']),raw6=np.sum(p['raw'][i]>6*p['raw_noise'])))
    for name,table in [('joint',rows),('pixels',details),('raw',controls)]:
        pd.DataFrame(table).to_csv(ROOT/f'{name}.csv',index=False,float_format='%.10g')
    print(pd.DataFrame(rows).round(2).to_string(index=False))
    print(pd.DataFrame(controls).round(2).to_string(index=False))


if __name__ == '__main__':
    diagnose()
