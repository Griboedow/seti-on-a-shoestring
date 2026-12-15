"""Use SpeX M-dwarf spectra to check the colour transfer in two clean windows."""
import hashlib
import re
import time
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from spx_data import ROOT, SCR
from stellar import target

BASE = 'https://irtf.ifa.hawaii.edu/~spex/IRTF_Spectral_Library/'
WINDOW = {5:(3.92,4.15),6:(4.57,4.96)}


def fetch(session, relative):
    p = SCR / relative.split('/')[-1]
    if not p.exists():
        r = session.get(BASE + relative, timeout=(15,60))
        r.raise_for_status()
        assert len(r.content) < 500_000
        p.write_bytes(r.content)
        time.sleep(2.)
    return p


def files():
    s = requests.Session()
    index = fetch(s,'References_files/All.html').read_text(encoding='utf-8')
    names = re.findall(r'href="\.\./Data/(M[0-5](?:\.5)?V_[^"]+?\.fits)"',index)
    assert len(names)>=10
    for name in names:
        if '_ext' not in name:
            yield fetch(s,'Data/'+name)


def calibrate():
    p = ROOT.parent / 'ring' / 'cache' / 'Ks.xml'
    if not p.exists():
        from spx_score import band_fraction
        band_fraction()
        p = SCR / 'Ks.xml'
    xml = ET.parse(p)
    k, rsr = np.array([[float(e.text) for e in row] for row in xml.findall('.//{*}TR')]).T
    vega = fits.getdata(ROOT.parent/'companion'/'data'/'alpha_lyr_stis_011.fits',1)
    nu = np.interp(k,vega['WAVELENGTH'],vega['FLUX']) * k**2 / 2.99792458e18 * 1.e26
    norm = np.trapezoid(nu*rsr/k,k)*10**(-.4*target().Ksmag)
    return k/1.e4, rsr, norm


def run():
    k, rsr, norm = calibrate()
    rows = []
    spectra = []
    for p in files():
        arr, h = fits.getdata(p,header=True)
        x,y,e = arr.astype(float)
        assert h['XUNITS']=='um' and h['YUNITS']=='Wm-2um-1'
        good = np.isfinite(x+y+e) & (y>0) & (e>0) & (y/e>4.)
        x,y,e = x[good],y[good],e[good]
        ix = np.argsort(x)
        x,y = x[ix],(y*x*x)[ix]
        scale = norm/np.trapezoid(np.interp(k,x,y)*rsr/k,k)
        row = dict(file=p.name, subtype=float(p.name[1:p.name.index('V')]),
                   sha256=hashlib.sha256(p.read_bytes()).hexdigest(), max_wave=x.max())
        for det,(lo,hi) in WINDOW.items():
            grid = np.arange(lo,hi+.001,.005)
            # A local median preserves the shape and avoids large telluric gaps.
            f = np.array([np.median(y[abs(x-wave)<.022])*scale if (abs(x-wave)<.022).sum()>=10 else np.nan
                         for wave in grid])
            row['coverage_'+str(det)] = np.isfinite(f).mean()
            if np.isfinite(f).mean()>=.8:
                row['median_'+str(det)] = np.nanmedian(f)
                for wave, flux in zip(grid,f):
                    spectra.append(dict(file=p.name,det=det,micron=wave,scaled_mJy=flux))
        rows.append(row)
    g = pd.DataFrame(rows)
    g['red_to_blue'] = g.median_6/g.median_5
    print(g.drop(columns='sha256').round(3).to_string(index=False))
    g.to_csv(ROOT / 'irtf.csv', index=False, float_format='%.9g')
    # Keep the resampled spectra in the local cache only.
    pd.DataFrame(spectra).to_csv(SCR / 'irtf_shapes.csv', index=False)


if __name__ == '__main__':
    run()
