"""Join the two physical ways of collecting charge without using calibrated smear."""
from astropy.io import fits
import numpy as np
from retrieve import paths, SCR

def load():
    with fits.open(paths['target']) as f:
        assert (f[0].header['MODULE'], f[0].header['OUTPUT']) == (13, 2)
        d = f[1].data
        a = {k:np.array(d[k], dtype=float) for k in ('TIME','POS_CORR1','POS_CORR2','QUALITY','CADENCENO')}
        b = f[1].header
        c = b['1CRV5P'] + np.arange(d['FLUX'].shape[2])
        aperture = np.abs(c-550) <= 1
        a['direct'] = np.nansum(d['FLUX'].astype(float), axis=(1,2))
        a['centre'] = np.nansum(d['FLUX'].astype(float)[:,:,aperture], axis=(1,2))
        a['direct_raw'] = np.sum(np.maximum(d['RAW_CNTS'].astype(float),0), axis=(1,2))
        a['factor'] = 12 * b['READTIME']/1070 * b['NUM_FRM'] / b['GAIN']
        a['dt'] = b['TIMEDEL']
        a['gain'] = b['GAIN']
        a['readnoise'] = b['READNOIS']
        a['t_exp'] = b['INT_TIME'] * b['NUM_FRM']
    with fits.open(paths['collateral']) as f:
        for bank,prefix in [('VIRTUAL','V'),('MASKED','')]:
            key = bank+'SMEAR'
            d = f[key].data
            b = f[key].header
            assert b['GAIN']==a['gain'] and b['NUM_FRM']==270
            assert np.array_equal(a['CADENCENO'],d['CADENCENO'])
            cols = f[key+'PIXELLIST'].data[key+'COL'].astype(int)
            assert np.array_equal(cols, np.arange(12,1112))
            raw = d[prefix+'SMEAR_RAW'].astype(float)
            raw[raw<0] = np.nan
            bgcols = raw[:,abs(cols-550)>30]
            good = np.isfinite(bgcols).any(axis=1)
            ref = np.full(len(raw),np.nan)
            ref[good] = np.nanmedian(bgcols[good], axis=1)
            near = raw[:,abs(cols-550)<=1]
            a[bank.lower()] = near.sum(axis=1) - 3*ref
            a[bank.lower()+'_adjacent'] = raw[:,(abs(cols-550)>=4)&(abs(cols-550)<=20)]-ref[:,None]
            a[bank.lower()+'_profile'] = raw[:,abs(cols-550)<=5]-ref[:,None]
    return a

if __name__ == '__main__':
    a = load()
    assert np.all(np.diff(a['CADENCENO'])==1)
    np.savez_compressed(SCR/'joined.npz', **a)
    q = a['QUALITY']==0
    print(len(q), q.sum(), np.median(a['centre'][q]), np.median(a['direct'][q]))
    for k in ('virtual','masked'):
        print(k,np.nanmedian(a[k+'_profile'][q],axis=0),np.nanmedian(a[k][q]),np.nanstd(a[k][q]))
    print('predicted counts per bank',a['factor']*np.median(a['centre'][q]))
