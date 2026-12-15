"""Test the held-out centred time series against a simple leakage model."""
import numpy as np
import pandas as pd
from motion_data import B, N, ROOT


def normalize(x):
    a = np.asarray(x, dtype=float)
    return a / np.nanmedian(a, axis=0)


def change(a):
    return np.nanmedian(a[-4:]) / np.nanmedian(a[:2]) - 1.


def rms(a):
    return np.sqrt(np.nanmean(a**2))


def medrad(a):
    return np.sqrt(np.nanmean(np.sum((a - np.nanmean(a, axis=0))**2, axis=1)))


def predict(beam, b, near):
    d = np.array([(near.ra - b.ra) * np.cos(np.radians(b.dec)), near.dec - b.dec]) * 3600.
    pm = np.array([b.pmra, b.pmdec]) * .001
    sig = beam / np.sqrt(8. * np.log(2.))
    rho = np.exp(-(d @ d) / (4. * sig**2))
    slope = rho * (pm @ d) / (2. * sig**2 * (1. - rho**2))
    return d, rho, slope


def solve(leg, independent, band, n='full'):
    def rows(d, obj):
        return d[d.objid == obj].sort_values('epoch').reset_index(drop=True)
    x = rows(leg, B)
    s = rows(leg, N)
    u = rows(independent, B)
    assert np.array_equal(x.epoch, np.arange(16)) and np.array_equal(x.epoch, u.epoch)
    beam = {1: 6.1, 2: 6.4}[band]
    d, rho, slope = predict(beam, x.iloc[0], s.iloc[0])
    unit = d / np.linalg.norm(d)
    t = 2016. + (u.mjd.to_numpy() - 57388.5) / 365.25
    delta = np.column_stack([(u.exp_ra - x.ra) * np.cos(np.radians(x.dec)), u.exp_dec - x.dec]) * 3600.
    # Convert the physically measured motion to expected differential flux.
    # The unknown constant neighbour term is removed by centring both series.
    sig = beam / np.sqrt(8.*np.log(2.))
    expected = (np.exp(-np.sum((delta - d)**2, axis=1)/(4*sig**2)) -
                rho*np.exp(-np.sum(delta**2, axis=1)/(4*sig**2))) / (1. - rho**2)
    expected -= np.median(expected)
    controls = leg[~leg.objid.isin([B, N])].groupby('objid').flux.median()
    if n != 'full':
        controls = controls.loc[np.abs(np.log(controls/x.flux.median())).nsmallest(int(n)).index]
    a = leg[leg.objid.isin(controls.index)]
    g = independent[independent.objid.isin(controls.index)]
    good = independent[(independent.near < 1.5) & (independent.flux > 0) & (independent.qf > .7)
                       & (independent.nm >= 5)]
    mask = u.epoch.isin(good[good.objid == B].epoch).to_numpy()
    g = good[good.objid.isin(controls.index)]
    def matrix(frame, col):
        return frame.pivot(index='epoch', columns='objid', values=col).reindex(
                index=x.epoch.to_numpy(), columns=controls.index).to_numpy()
    c, f = normalize(matrix(a, 'flux')), normalize(matrix(g, 'flux'))
    assert np.nanmin(np.sum(np.isfinite(f), axis=1)) >= min(len(controls)-1, 8)
    lf = np.nanmedian(c, axis=1)
    uf = np.nanmedian(f, axis=1)
    def corrected(values):
        return normalize(np.asarray(values) / lf)
    raw = corrected(x.flux)
    merged = corrected(x.flux + rho * s.flux)
    total = corrected(x.flux + s.flux)
    self_fit = normalize(np.where(mask, u.flux, np.nan) / uf)
    n_q = s.flux.to_numpy() / x.flux.median()
    change_q = n_q - np.median(n_q)
    n_med = np.median(s.flux.to_numpy() / lf)
    rel_q = (s.flux.to_numpy()/lf - n_med) / np.median(x.flux.to_numpy()/lf)
    e, north = np.nanmedian(matrix(g, 'east'), axis=1), np.nanmedian(matrix(g, 'north'), axis=1)
    error = np.column_stack([u.east.to_numpy() - e, u.north.to_numpy() - north])
    error[~mask] = np.nan
    observed = error + delta
    year = t - 2016.
    design = np.column_stack([np.ones(len(t)), year, u.forward.to_numpy(dtype=float) - .5])
    bias = np.linalg.lstsq(design[mask], error[mask], rcond=None)[0]
    a_slope = np.polyfit(t, n_q, 1)[0]
    centered = [dict(objid=int(k), band=band, sample=n, first_two_change=change(
            normalize(f[:, j] / np.nanmedian(np.delete(f, j, axis=1), axis=1))))
                for j, k in enumerate(controls.index)]
    cdf = pd.DataFrame(centered)
    test = dict(band=band, sample=n, controls=len(controls), n_good=int(mask.sum()), fwhm=beam,
                overlap=rho, slope_predicted=slope, slope_measured=a_slope,
                slope_field=np.polyfit(t, rel_q, 1)[0], anticorr=np.corrcoef(raw, rel_q)[0,1],
                raw_change=change(x.flux.to_numpy()), star_change=change(raw),
                projected_change=change(merged), sum_change=change(total), independent_change=change(self_fit),
                within_four_pct=abs(change(self_fit)) < .04, closer_projection=rms(merged-self_fit)<rms(raw-self_fit),
                rms_star=rms(raw-self_fit), rms_projection=rms(merged-self_fit), rms_sum=rms(total-self_fit),
                scatter_independent=rms(self_fit - 1.),
                n_controls_larger=int((cdf.first_two_change.abs() >= abs(change(self_fit))).sum()),
                corr_projected=np.corrcoef(expected, rel_q)[0, 1], rms_fixed=medrad(observed),
                rms_moving=medrad(error), closer_moving=medrad(error) < medrad(observed),
                pm_e=x.pmra.iloc[0]+1000*bias[1, 0], pm_n=x.pmdec.iloc[0]+1000*bias[1, 1],
                e_2016=1000*bias[0, 0], n_2016=1000*bias[0, 1],
                e_flip=1000*bias[2, 0], n_flip=1000*bias[2, 1])
    for sign, tag in [(True, 'forward'), (False, 'backward')]:
        sel = (u.forward.to_numpy() == sign) & mask
        if sel.sum() >= 4:
            w = self_fit[sel]
            test[tag+'_change'] = np.median(w[-2:])/w[0] - 1.
            test[tag+'_star_rms'] = rms(raw[sel] - w)
            test[tag+'_projected_rms'] = rms(merged[sel] - w)
    timeline = pd.DataFrame(dict(band=band, epoch=u.epoch, year=t, forward=u.forward, accepted=mask,
                          star=raw, projected=merged, total=total, centered=self_fit, nearby=change_q,
                          nearby_corr=rel_q, predicted=expected, legacy_field=lf, untimely_field=uf,
                          corr_east=error[:,0], corr_north=error[:,1], east_2016=observed[:,0],
                          north_2016=observed[:,1], gaia_along=delta @ unit, measured_along=observed @ unit))
    return test, timeline, cdf


def run():
    legacy = pd.read_csv(ROOT / 'legacy_epochs.csv')
    independent = pd.read_csv(ROOT / 'independent_epochs.csv')
    tests, frames, stars = [], [], []
    for band in [1, 2]:
        for n in ['full', '8', '5']:
            test, frame, comp = solve(legacy[legacy.band == band], independent[independent.band == band], band, n)
            tests.append(test)
            if n == 'full':
                frames.append(frame)
                stars.append(comp)
    pd.DataFrame(tests).to_csv(ROOT / 'motion_summary.csv', index=False, float_format='%.10g')
    pd.concat(frames).to_csv(ROOT / 'motion_epochs.csv', index=False, float_format='%.10g')
    pd.concat(stars).to_csv(ROOT / 'motion_controls.csv', index=False, float_format='%.9g')
    print(pd.DataFrame(tests).set_index(['band', 'sample']).T.to_string())


if __name__ == '__main__':
    run()
