"""Transfer the halo from other bright stars at the same detector offset."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from w2_image import ROOT, SCR, XX, YY, acquire, train, fit, shift_image


def patches(a, k):
    image, h = fits.getdata(SCR / 'deep_w2.fits', header=True)
    w = WCS(h)
    u = fits.getdata(SCR / '3188m288_w2_e006.cat.fits.gz',1)
    bright = u[(u['flux']>.4e6) & (u['flux']<2.2e6) & (u['primary']==1)]
    coord = SkyCoord(bright['ra'], bright['dec'], unit='deg')
    ix = np.argmin(coord.separation(SkyCoord(319.11655082,-28.51080922,unit='deg')))
    p = w.all_world2pix(np.column_stack([bright['ra'],bright['dec']]), 0)
    b = w.all_world2pix([[a.iloc[k].ra,a.iloc[k].dec]],0)[0]
    centres = p + (np.rint(b)-p[ix])
    assert np.min(np.r_[centres.flatten(), (2047-centres).flatten()]) > 12
    fields = []
    for j, (x,y) in enumerate(centres):
        if j==ix:
            continue
        x0,y0 = np.rint([x,y]).astype(int)
        cutout = image[y0-11:y0+12, x0-11:x0+12]
        scale = bright['flux'][ix] / (bright['flux'][j]*a.iloc[k].w2)
        patch = map_coordinates(cutout,[YY+11+y-y0,XX+11+x-x0], order=3) * scale
        fields.append((bright['unwise_detid'][j], bright['flux'][j], bright['qf'][j], patch.ravel()))
    return fields


def run():
    data, start, blur, delta, a, k = acquire()
    fields = patches(a,k)
    group = np.array([t[3] for t in fields])
    fields += [('median', np.nan, np.nan, np.median(group, axis=0))]
    perm = np.random.default_rng(20261215).permutation(len(a))
    splits = np.array_split(perm, 5)
    results = []
    for held in splits:
        use = np.setdiff1d(perm,np.r_[held,k])
        profile = train(data[use],start[use])
        xy, _, bg, base, _ = fit(data[held],start[held],profile,4.5,delta,blur[held])
        mock = shift_image(data[held],bg,delta)
        for name, flux, qf, patch in fields:
            test = data[held] + patch
            test[held==k] -= 2.*patch
            for add in [0., .02]:
                f = fit(test + add*mock,xy,profile,4.5,delta,blur[held])[3]
                results.append(pd.DataFrame(dict(halo=name, flux=flux, qf=qf, injected=add,
                      name=a.index[held], is_b=(held==k), measured=f, original=base)))
    g = pd.concat(results)
    g.to_csv(SCR / 'primary_tests.csv', index=False)
    threshold = g[g.is_b].original.median()
    table = []
    for (name,add), z in g.groupby(['halo','injected']):
        b = z[z.is_b].iloc[0]
        c = z[~z.is_b]
        table.append(dict(halo=name, flux=b.flux, qf=b.qf, injected=add,
                   B_minus_halo=b.measured, bias_controls=(c.measured - c.original - add).median(),
                   n_higher_B=int((c.measured>=threshold).sum()), n=len(c)))
    out = pd.DataFrame(table)
    out.to_csv(ROOT / 'w2_primary.csv', index=False, float_format='%.8g')
    print(out[out.injected==0].round(5).to_string(index=False))
    for add,h in out[out.halo!='median'].groupby('injected'):
        print(add,h.n_higher_B.sum(),h.n.sum(),h.B_minus_halo.quantile([.05,.5,.95]).round(6).to_list())


if __name__ == '__main__':
    run()
