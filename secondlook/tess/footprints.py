"""Regenerate the conservative source-ID intervals (optional astropy-healpix 2.0.1)."""
from astropy_healpix import HEALPix
from astropy import units as u
from retrieve import ROOT, np, pd


def ranges(d, radius, level):
    hp = HEALPix(nside=2**level,order='nested',frame='icrs')
    step = 2**(35+2*(12-level))
    for r in d.itertuples():
        cells = np.sort(hp.cone_search_lonlat(r.ra*u.deg,r.dec*u.deg,radius*u.arcsec))
        for group in np.split(cells,np.flatnonzero(np.diff(cells)>1)+1):
            yield dict(key_id=r.key_id,first_id=int(group[0])*step,last_id=(int(group[-1])+1)*step-1)


if __name__ == '__main__':
    d=pd.read_csv(ROOT/'targets.csv')
    for name,q,rad,lev in [('hosts',d[d.group=='FA'],60,12),('models',d,180,9)]:
        pd.DataFrame(ranges(q,rad,lev)).to_csv(ROOT/(name+'_ranges.csv'),index=False)
