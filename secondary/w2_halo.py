"""Compare rotated positions and add the measured halo of the bright primary."""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from w2_image import ROOT, SCR, XX, YY, acquire, train, fit


def run():
    data, start, blur, delta, a, k = acquire()
    image, h = fits.getdata(SCR / 'deep_w2.fits', header=True)
    w = WCS(h)
    centres = w.all_world2pix([[319.11655081995,-28.51080921746],[319.1130058982,-28.49887800707]], 0)
    r = centres[1] - centres[0]
    perm = np.random.default_rng(20261215).permutation(len(a))
    rows = []
    for fold, held in enumerate(np.array_split(perm, 5)):
        profile = train(data[np.setdiff1d(perm,np.r_[held,k])], start[np.setdiff1d(perm,np.r_[held,k])])
        xy, _, _, _, _ = fit(data[held],start[held],profile,4.5,smear=blur[held])
        for deg in np.arange(0,360,15):
            c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg))
            rot = np.array([[c,-s],[s,c]])
            vec = rot @ delta
            test = fit(data[held],xy,profile,4.5,vec,blur[held])[3]
            where = centres[0] + rot @ r
            masked = np.linalg.norm(where-centres[1]) < 10.
            if not masked:
                # Preserve native pixels and the relative direction toward the primary.
                x,y = np.rint(where).astype(int)
                patch = image[YY+y,XX+x].ravel()/a.iloc[k].w2
                contaminated = fit(data[held]+patch,xy,profile,4.5,vec,blur[held])[3]
                peak = np.max(patch)
            else:
                contaminated = np.full(len(held), np.nan)
                peak = np.nan
            rows.append(pd.DataFrame(dict(name=a.index[held],is_b=(held==k),angle=deg,
                         north_arcsec=vec[1]*2.75,east_arcsec=-vec[0]*2.75,ratio=test,with_halo=contaminated,
                         patch_peak=peak)))
    g = pd.concat(rows)
    g.to_csv(SCR / 'halo_tests.csv', index=False)
    tables = []
    threshold = g[g.is_b & (g.angle == 0)].ratio.item()
    for deg,t in g.groupby('angle'):
        b = t[t.is_b].iloc[0]
        c = t[~t.is_b]
        diff = c.with_halo - c.ratio
        tables.append(dict(angle=deg, east_arcsec=b.east_arcsec,north_arcsec=b.north_arcsec,
            B=b.ratio,median=c.ratio.median(),p05=c.ratio.quantile(.05),p95=c.ratio.quantile(.95),
            n_above_nominal=int((c.ratio>=threshold).sum()),n_above_B=int((c.ratio>=b.ratio).sum()),
            peak=b.patch_peak,halo_bias=diff.median(),halo_above_nominal=int((c.with_halo>=threshold).sum())
            if np.isfinite(b.patch_peak) else np.nan))
    d = pd.DataFrame(tables)
    d.to_csv(ROOT / 'w2_halo.csv', index=False, float_format='%.8g')
    print(d.round(5).to_string(index=False))
    cc = g[~g.is_b]
    other = cc[cc.with_halo.notna()]
    print('Equal or greater angles, target', sum(d.B>=threshold),'controls with any such angle',
          (cc.groupby('name').ratio.max()>=threshold).sum(), 'of',cc.name.nunique())
    print('Matched rotations', len(other), 'as high before', sum(other.ratio>=threshold),
          'after',sum(other.with_halo>=threshold))


if __name__ == '__main__':
    run()
