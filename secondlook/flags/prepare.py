"""Align DR24 exposure midpoints with the TESS ephemerides. Keep the veto."""
import sys
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
from acquire import ROOT,SCR

iers.conf.auto_download = False
PALOMAR = EarthLocation.from_geodetic(-116.863,33.357,1706)


def distances(d,ra,dec):
    dra = (d.ra-ra)*np.cos(np.deg2rad(dec))
    return np.hypot(dra,d.dec-dec)*3600


def calibrated(d,ra,dec):
    d = d[(d.magerr>0)&(d.magerr<=.1)&d.filtercode.isin(['zg','zr'])&
          d.mag.between(13,21)].copy()
    # Median position after the magnitude and precision cuts. Median of flux,
    # including both eclipses, on clean detections only.
    d['raw'] = 10.**(-.4*(d.mag-16.))
    ids = d.groupby('oid').agg(ra=('ra','median'),dec=('dec','median'),band=('filtercode','first'))
    ids['sep'] = distances(ids,ra,dec)
    ids = ids.join(d[d.catflags==0].groupby('oid').raw.agg(['median','size']))
    ids = ids.loc[ids['size']>=30]
    d = d[d.oid.isin(ids.index)].copy()
    d['sep'] = d.oid.map(ids.sep)
    d['flux'] = d.raw/d.oid.map(ids['median'])
    return d,ids


def reduce_target(r):
    raw = pd.read_csv(SCR/f'{r.tic}.csv')
    d,ids = calibrated(raw,r.ra,r.dec)
    d = d[d.sep<=1.2].sort_values(['sep','oid']).drop_duplicates('expid')
    d = d.sort_values('mjd').copy()
    meta = dict(tic=r.tic,raw=len(raw),retained=len(d))
    ids = ids[ids.index.isin(d.oid)].copy()
    if not len(d):
        return d,ids,meta
    t = Time(d.mjd.values+d.exptime.values/172800,format='mjd',scale='utc',location=PALOMAR)
    pos = SkyCoord(r.ra,r.dec,unit='deg')
    d['btjd'] = (t.tdb+t.light_travel_time(pos)).jd-2457000.
    # Check DR24 section 10 note 15 against the reported heliocentric times.
    calc = t.utc.jd+t.light_travel_time(pos,kind='heliocentric').to_value('day')
    meta['max_time_error_s'] = np.max(abs(calc-d.hjd.values))*86400
    assert meta['max_time_error_s']<1.
    d['flux'] = d.flux.astype('f4')
    d['band'] = d.filtercode.str[1]
    d['tic'] = r.tic
    ids['tic'] = r.tic
    return d,ids,meta


def main(partial=False):
    sample = pd.read_csv(ROOT/'sample.csv')
    records,curves,settings,fields = [],[],[],[]
    for r in sample.itertuples():
        if partial and not (SCR/f'{r.tic}.csv').exists():
            break
        d,ids,meta = reduce_target(r)
        records.append(meta)
        if not len(d):
            continue
        curves.append(d)
        settings.append(ids)
        if len(fields)<12:
            delta = abs(((d.btjd-r.btjd+r.period/2)%r.period)-r.period/2)
            inside = d[(d.catflags==32768)&(delta<=r.width/4)].copy()
            if len(inside):
                row = inside.loc[delta[inside.index].idxmin()]
                fields.append(dict(tic=r.tic,ra=r.ra,dec=r.dec,expid=row.expid,mjd=row.mjd,
                                   band=row.band,flux=row.flux))
        if partial and len(fields)==12:
            break
    print(len(records),'targets processed,',len(fields),'field checks',flush=True)
    if not partial or len(fields)==12:
        pd.DataFrame(fields).to_csv(ROOT/'field_selection.csv',index=False,float_format='%.14g')
    if partial:
        return
    obs = pd.concat(curves,ignore_index=True)
    bands = pd.concat(settings)
    assert bands.index.is_unique and len(bands)<65536
    bands.to_csv(ROOT/'objects.csv',float_format='%.12g')
    pd.DataFrame(records).to_csv(ROOT/'coverage.csv',index=False,float_format='%.6g')
    np.savez_compressed(ROOT/'epochs.npz',oid=bands.index.get_indexer(obs.oid).astype('u2'),
                        btjd=obs.btjd.to_numpy(),flux=obs.flux.to_numpy(),
                        flags=obs.catflags.to_numpy('u2'))


if __name__=='__main__':
    main('--partial' in sys.argv)
