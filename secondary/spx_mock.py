"""Inject faint sources into actual sky at the radius of HD 202410 B."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from astropy.time import Time
from scipy.ndimage import spline_filter
from spx_fit import common, refit, primary, OLD, NEIGHBOUR
from spx_forced import fixed, signed_spectrum
from spx_score import stars, control, scatter, KS, Q
from spx_data import ROOT, SCR, file_for
from stellar import target
from forecast import thermal


def ring(a, b):
    p = ROOT.parent/'companion'/'data'/'nearby.tbl'
    d = Table.read(p, format='ascii.ipac').to_pandas()
    d = d[(d.w2mpro < 15.2) | (d.w1mpro < 15.5)]
    ref = np.array([a.RA_ICRS, a.DE_ICRS])
    scale = np.array([3600.*np.cos(np.radians(ref[1])),3600.])
    xy = (d[['ra','dec']].to_numpy() - ref) * scale
    vec = (np.array([b.RA_ICRS,b.DE_ICRS]) - ref) * scale
    result = []
    for theta in range(45,316,15):
        u, v = np.cos(np.radians(theta)), np.sin(np.radians(theta))
        delta = np.array([[u,-v],[v,u]]) @ vec
        gap = np.linalg.norm(xy-delta,axis=1).min()
        if gap >= 18.:
            result.append(dict(angle=theta, east=delta[0], north=delta[1], nearest=gap))
    return pd.DataFrame(result)


def free_fit(xy, profile, d, noise):
    p = refit(xy, profile, d, noise)
    m = common.response(xy,p[:2],profile)
    x = np.column_stack([m,np.ones(len(d)),*xy])
    r = (d-x@p[2:])/noise
    # Same robust objective as the free fit. Approximate its Jacobian by
    # central differences to compute the signal-to-noise acceptance check.
    gradients = np.stack([(common.response(xy,p[:2]+h,profile)-common.response(xy,p[:2]-h,profile))
                        * p[2]/.0002 for h in np.eye(2)*.0001],axis=1)
    jac = np.column_stack([gradients,x]) / noise[:,None] / (1. + (r[:,None]/3.)**2)**.75
    err = np.sqrt(np.linalg.pinv(jac.T@jac)[2,2])
    accepted = bool(m.sum()>.90 and np.max(np.abs(p[:2]))<.45 and scatter(r)<4 and p[2]/err>30.)
    return p, accepted


def simulate(r, positions, predict, a, b):
    rng = np.random.default_rng(4519+int(r.key[3:]))
    with fits.open(file_for(r)) as h:
        hdr = h['IMAGE'].header
        tc = Time(hdr['MJD-AVG'],format='mjd',scale='utc')
        w = WCS(hdr,h).celestial
        spectral = WCS(hdr,h,key='W')
        current = common.position(b,tc)
        loc = common.position(a,tc)
        scale = np.array([3600.*np.cos(np.radians(loc[1])),3600.])
        mock = loc + positions[['east','north']].to_numpy()/scale
        xy0 = w.all_world2pix(np.vstack([current,OLD,NEIGHBOUR,mock]),0)
        x,y = xy0[0]
        jac = (w.all_pix2world([[x+1,y],[x,y+1]],0)-current) * scale
        factor = abs(np.linalg.det(jac))*(np.pi/648000.)**2 * 1.e9
        data = h['IMAGE'].data.astype(float)*factor
        var = h['VARIANCE'].data.astype(float)*factor**2
        flags = h['FLAGS'].data.astype('i8')
        ok = np.isfinite(data+var)&(var>0)&((flags&~(1<<21))==0)
        grid = h['EPSF'].data
        xx,yy = np.indices(data.shape)[::-1]
        def psf(pos):
            xc,yc = pos
            i = np.argmin((grid['XCENTER']-(xc+1-hdr['CRPIX1A']))**2+
                          (grid['YCENTER']-(yc+1-hdr['CRPIX2A']))**2)
            return spline_filter(grid['EPSF'][i].astype(float),order=3)
        # Estimate the source-noise coefficient from the variance in the
        # real stellar core relative to the sky on this exposure.
        xy = np.array([xx[ok]-x,yy[ok]-y])
        rad = np.hypot(*xy)
        base = predict(np.array([r.wave])).item()
        m = common.response(xy,np.zeros(2),psf(xy0[0]))*base
        high, low = (rad<1.5)&(m>base*.04), (rad>4)&(rad<7)
        if high.sum()<1 or low.sum()<15:
            return []
        coeff = max(0.,np.median((var[ok][high]-np.median(var[ok][low]))/m[high]))
        shift = np.array([r.a_dx,r.a_dy]) if r.a_accepted else np.zeros(2)
        out = []
        for theta,pt in zip(positions.angle,xy0[3:]):
            wave = spectral.wcs_pix2world([pt],0)[0,0]
            if not (control.INTERVAL[r.det][0]<=wave<=control.INTERVAL[r.det][1]):
                continue
            src = predict(np.array([wave])).item()
            kernel = psf(pt)
            use = ok & (np.hypot(xx-pt[0],yy-pt[1])<=3.55)
            xy = np.array([xx[use]-pt[0],yy[use]-pt[1]])
            nominal = common.response(xy,np.zeros(2),kernel)
            if len(nominal)<23 or nominal.sum()<.8:
                continue
            blank = fixed(xy,kernel,data[use],np.sqrt(var[use]),np.zeros(2))[0]
            standard = rng.normal(size=len(nominal))
            for kind,temp,dr in [('none',0,np.zeros(2)), ('co600',600,np.zeros(2)),
                                 ('old600',600,xy0[1]-xy0[0]),('near600',600,xy0[2]-xy0[0]),
                                 ('co1000',1000,np.zeros(2)),('old1000',1000,xy0[1]-xy0[0]),
                                 ('near1000',1000,xy0[2]-xy0[0])]:
                factor_k = 1./(1.-KS[temp]*Q) if temp else 1.
                excess = thermal(wave,temp)*factor_k if temp else 0.
                star_flux = src*(1.-KS[temp]*factor_k) if temp else src
                signal = (star_flux*common.response(xy,shift,kernel)+
                          excess*common.response(xy,shift+dr,kernel))
                extra_variance = np.maximum(0.,coeff*signal)
                obs = data[use]+signal+standard*np.sqrt(extra_variance)
                noise = np.sqrt(var[use]+extra_variance)
                q, acc = free_fit(xy,kernel,obs,noise)
                signed = fixed(xy,kernel,obs,noise,np.zeros(2))[0]
                offset = (q[:2]-shift)@jac
                out.append(dict(key=r.key,release=r.release,det=r.det,angle=theta,kind=kind,
                                wave=wave,base=src,truth=star_flux+excess,blank=blank,
                                forced=signed if nominal.sum()>=.90 else np.nan,
                                free=q[2],accepted=acc,east=offset[0],north=offset[1],
                                noise_coefficient=coeff,anchor=bool(r.a_accepted)))
    return out


def run():
    a,b = primary(),target()
    sites = ring(a,b)
    sites.to_csv(ROOT/'mock_sites.csv',index=False,float_format='%.9g')
    d = pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
    library = pd.read_csv(ROOT/'forced.csv',dtype={'id':str})
    out = []
    cache = SCR/'mock_two_temperatures'
    cache.mkdir(exist_ok=True)
    for det in [5,6]:
        pred = signed_spectrum(stars(library,det,'primary'),det)
        for r in d[d.det==det].itertuples():
            path = cache/(r.key+'.json')
            if not path.exists():
                z = simulate(r,sites,pred,a,b)
                path.write_text(json.dumps(z,default=lambda obj:obj.item()))
            out.extend(json.loads(path.read_text()))
    samples = pd.DataFrame(out)
    samples.to_csv(SCR/'mock_detail.csv',index=False)
    rows = []
    for keys,t in samples.groupby(['release','det','angle','kind']):
        row = dict(zip(['release','det','angle','kind'],keys))
        row.update(n=len(t),blank=np.median(t.blank/t.base),coefficient=t.noise_coefficient.median())
        for name,keep in [('forced',t.forced.notna()),('free',t.accepted),('all_free',t.free.notna())]:
            q = t[keep]
            row[name+'_n'] = len(q)
            if len(q)<control.MINIMUM:
                continue
            col = 'forced' if name=='forced' else 'free'
            row[name+'_ratio'] = np.median(q[col]/q.base)
            row[name+'_error'] = np.median(q[col]/q.truth)-1.
        q = t[t.anchor & t.accepted]
        row.update(anchored=len(q))
        if len(q)>=control.MINIMUM:
            row.update(east=q.east.median(),north=q.north.median())
        rows.append(row)
    f = pd.DataFrame(rows)
    f.to_csv(ROOT/'mock_results.csv',index=False,float_format='%.9g')
    print(f.groupby(['release','det','kind']).median(numeric_only=True).round(4).to_string())


if __name__ == '__main__':
    run()
