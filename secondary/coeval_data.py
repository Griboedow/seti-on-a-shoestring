"""Reproduce the 2010 sample and collect simultaneous WISE field photometry."""
import hashlib
import io
import re
import time
import warnings
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import distance_transform_edt, map_coordinates, spline_filter
from coverage import ROOT, SCR

warnings.filterwarnings('ignore',category=FITSFixedWarning)
A = '6790307049748417792'
B = '6790307118467895040'
OLD = ROOT.parent/'companion'
GATOR = 'https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query'
BASE = 'https://irsa.ipac.caltech.edu/ibe/data/wise/allsky/4band_p1bm_frm'
STORAGE = SCR/'coeval'
STORAGE.mkdir(exist_ok=True)


def visits():
    d = pd.read_csv(ROOT.parent/'twins'/'exposures.csv',dtype={'id':str})
    x = d[(d.id==B)&d.usable&(d.bands==4)].sort_values('mjd')
    assert len(x)==10
    return x


def catalogue(s):
    p = STORAGE/'field.tbl'
    if not p.exists():
        cols = ('ra,dec,mjd,scan_id,frame_num,w2mpro,w2sigmpro,w3mpro,w3sigmpro,w3snr,w3flux,'
                'w3sigflux,w3rchi2,cc_flags,ph_qual,sso_flg,qual_frame,moon_masked')
        params = dict(catalog='allsky_4band_p1bs_psd',spatial='cone',objstr='319.113 -28.49888',
                      radius=3599,radunits='arcsec',outfmt=1,selcols=cols,
                      constraints='mjd > 55318 and mjd < 55318.89 and w2mpro < 12.5 and w2mpro > 6')
        with s.get(GATOR,params=params,stream=True,timeout=(15,210)) as resp:
            resp.raise_for_status()
            payload = resp.raw.read(12_000_000,decode_content=True)
            assert len(payload)<12_000_000 and b'RowsRetrieved' in payload, payload[:450]
        p.write_bytes(payload)
        time.sleep(8.)
    n = int(re.search(rb'RowsRetrieved\s*=\s*(\d+)',p.read_bytes()).group(1))
    data = Table.read(p,format='ascii.ipac').to_pandas()
    assert n==len(data)
    keep = visits()[['scan_id','frame_num']]
    q = data.merge(keep,on=['scan_id','frame_num'],validate='many_to_one')
    assert q.scan_id.nunique()==10
    print('Retrieved',n,'rows,',len(q),'in matching frames',flush=True)
    return q


def coordinates():
    # This is the same Gaia query saved by w2_data.py, including the rest of the field.
    p = SCR/'gaia_tile.tsv'
    t = [line for line in p.read_text(encoding='utf-8').splitlines() if line.strip() and not line.startswith('#')]
    lines = [t[0]] + [line for line in t[1:] if line.split('\t',1)[0].strip().isdigit()]
    d = pd.read_csv(io.StringIO('\n'.join(lines)),sep='\t',dtype=str).apply(lambda s:s.str.strip())
    for col in d.columns:
        if col!='Source':
            d[col] = pd.to_numeric(d[col],errors='coerce')
    d = d.dropna(subset=['RA_ICRS','DE_ICRS','pmRA','pmDE']).copy()
    d['ra10'] = d.RA_ICRS-5.5*d.pmRA/(3.6e6*np.cos(np.radians(d.DE_ICRS)))
    d['dec10'] = d.DE_ICRS-5.5*d.pmDE/3.6e6
    # For A and B use exactly the sky coordinates of the earlier image measurement.
    old = pd.read_csv(ROOT.parent/'twins'/'targets.csv',dtype={'id':str}).set_index('id')
    for star in [A,B]:
        d.loc[d.Source==star,['ra10','dec10']] = old.loc[star,['ra10','dec10']].to_numpy(dtype=float)
    assert len(d[d.Source.isin([A,B])])==2
    return d.reset_index(drop=True)


def match(raw):
    gaia = coordinates()
    sky = SkyCoord(gaia.ra10,gaia.dec10,unit='deg')
    x = SkyCoord(raw.ra,raw.dec,unit='deg')
    j, dist, _ = x.match_to_catalog_sky(sky)
    data = raw.copy()
    data['offset'] = dist.arcsec
    for column in ['Source','ra10','dec10','Gmag','RUWE','NSS']:
        data[column] = gaia[column].to_numpy()[j]
    data = data[data.offset<1.5].copy()
    data = data[~data.duplicated(['Source','scan_id'],keep=False)].copy()
    data['clean'] = ((data.qual_frame>0)&(data.sso_flg==0)&(data.cc_flags.str[1:3]=='00')
                     &(data.moon_masked.str[1:3]=='00')&data.w2sigmpro.notna()&data.w3flux.notna()
                     &(data.w3sigflux>0)&(data.RUWE<1.4)&(data.NSS==0))
    data['flux2'] = 1.e9*10.**(-.4*data.w2mpro)
    # Keep signed W3 measurements including formally undetected sources.
    for scan,g in data.groupby('scan_id'):
        bright = g[g.clean & (g.w3snr>=5) & (g.w3flux>0) & g.w3sigmpro.notna() & ~g.Source.isin([A,B])]
        assert len(bright)>=3,scan
        scale = np.median((1.e9*10.**(-.4*bright.w3mpro))/bright.w3flux)
        data.loc[g.index,'flux3'] = scale*g.w3flux
        data.loc[g.index,'calibrators'] = len(bright)
    data = data.sort_values(['Source','mjd'])
    data.to_csv(ROOT/'coeval_sources.csv',index=False,float_format='%.13g')
    assert data[data.clean & data.Source.isin([A,B])].shape[0]==20
    return data


def frame(s, scan, num, band):
    name = f'{scan}{num:03d}-w{band}-int-1b.fits'
    path = STORAGE/name
    if not path.exists():
        url = f'{BASE}/{scan[-2:]}/{scan}/{num:03d}/{name}'
        with s.get(url,timeout=(15,120),stream=True) as resp:
            resp.raise_for_status()
            payload = resp.raw.read(5_000_000,decode_content=True)
        assert len(payload)<5_000_000 and payload.startswith(b'SIMPLE')
        with fits.open(io.BytesIO(payload)) as h:
            assert h[0].data.shape==(1016,1016) and h[0].header['SCAN']==scan
        path.write_bytes(payload)
        print('Received',name,len(payload),flush=True)
        time.sleep(7.)
    return path


def fit_image(path, stars):
    img,h = fits.getdata(path,header=True)
    w = WCS(h)
    pos = w.all_world2pix(stars[['ra10','dec10']].to_numpy(),0)
    ax,ay = pos[stars.Source.to_numpy()==A][0]
    b = pos[stars.Source.to_numpy()==B][0]
    legacy = pd.read_csv(ROOT.parent/'twins'/'legacy.csv')
    obj = legacy[legacy.objid==4365].iloc[0]
    delta = w.all_world2pix([[obj.ra,obj.dec]],0)[0]-b
    # Interpolate just the area around A. The aperture and sky projection
    # match companion/spatial.py. Retain the sign of each fitted amplitude.
    ix,iy = np.rint([ax,ay]).astype(int)
    patch = img[iy-20:iy+21,ix-20:ix+21].astype(float)
    assert patch.shape==(41,41)
    fix = distance_transform_edt(~np.isfinite(patch),return_distances=False,return_indices=True)
    coeff = spline_filter(patch[tuple(fix)],order=3)
    out = []
    for star, center in zip(stars.itertuples(),pos):
        x,y = center
        if star.Source==A or min(x,y,1015-x,1015-y)<6:
            continue
        u,v = np.rint(center).astype(int)
        yy,xx = np.mgrid[v-5:v+6,u-5:u+6]
        data = img[yy,xx].astype(float)
        keep = (np.hypot(xx-x,yy-y)<=5.) & np.isfinite(data)
        if keep.sum()<60:
            continue
        dx,dy = xx[keep]-x,yy[keep]-y
        def psf(shift):
            return map_coordinates(coeff,[dy+ay-iy+20.-shift[1], dx+ax-ix+20.-shift[0]],
                                   order=3,prefilter=False)
        m = np.stack([psf((0.,0.)),psf(delta),np.ones(len(dx)),dx,dy],axis=1)
        beta = np.linalg.lstsq(m,data[keep],rcond=None)[0]
        mono = np.linalg.lstsq(m[:,[0,2,3,4]],data[keep],rcond=None)[0][0]
        out.append(dict(Source=star.Source,scan_id=star.scan_id,star=beta[0],near=beta[1],single=mono,
                       n_pixels=int(keep.sum()),x=x,y=y))
    return pd.DataFrame(out)


def run():
    s = requests.Session()
    raw = catalogue(s)
    sources = match(raw)
    results = []
    files = []
    for r in visits().itertuples():
        q = sources[sources.scan_id==r.scan_id]
        for band in [2,3]:
            p = frame(s,r.scan_id,r.frame_num,band)
            files.append(dict(name=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
            f = fit_image(p,q)
            f['band'] = band
            results.append(f)
    table = pd.concat(results,ignore_index=True)
    inputs = STORAGE/'field.tbl'
    files.append(dict(name=inputs.name,bytes=inputs.stat().st_size,sha256=hashlib.sha256(inputs.read_bytes()).hexdigest()))
    pd.DataFrame(files).to_csv(ROOT/'coeval_inputs.csv',index=False)
    table.to_csv(ROOT/'coeval_images.csv',index=False,float_format='%.11g')
    previous = pd.read_csv(OLD/'individual.csv').rename(columns={'scan':'scan_id'})
    check = table[table.Source==B].merge(previous,on=['scan_id','band'],suffixes=('_new','_old'))
    assert len(check)==20
    print('Largest fit discrepancy',np.max(np.abs(check.star_new-check.star_old)))


if __name__ == '__main__':
    run()
