"""Score ZTF data at fixed Kepler times, including the actual ground cadence."""
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
from astropy.utils import iers
import astropy.units as u
from archive import ROOT, SCR

iers.conf.auto_download = False
PALOMAR = EarthLocation.from_geodetic(-116.863*u.deg, 33.357*u.deg, 1706*u.m)
N = 2000


def measurements(r):
    d = pd.read_csv(SCR / (r.kepoi_name+'.csv'))
    d = d[(d.catflags == 0) & (d.magerr > 0) & (d.magerr <= .10)
          & d.mag.between(12.5, 21, inclusive='neither') & d.filtercode.isin(['zg','zr'])].copy()
    keep = []
    for _, g in d.groupby('oid'):
        sep = 3600*np.hypot((g.ra.median() - r.ra) * np.cos(np.deg2rad(r.dec)),
                            g.dec.median() - r.dec)
        if sep <= 1.5 and len(g) >= 30:
            keep.append(g.assign(flux=10**(-.4*(g.mag-g.mag.median()))))
    if not keep:
        return None
    d = pd.concat(keep).sort_values('mjd')
    assert d.expid.is_unique
    t = Time(d.mjd.values + d.exptime.values / 172800, format='mjd', scale='utc',
             location=PALOMAR)
    pos = SkyCoord(r.ra, r.dec, unit='deg')
    d['bjd'] = (t.tdb + t.light_travel_time(pos)).jd
    d['turns'] = (d.bjd - 2454833. - r.koi_time0bk) / r.koi_period
    return d


def scan(x, width, base):
    # For each exposure, enumerate shifted box centers that include it.
    lo = np.ceil((x - base - width/2)*N).astype(int)
    hi = np.floor((x - base + width/2)*N).astype(int)
    size = hi-lo+1
    indices = np.repeat(np.arange(len(x)), size)
    bins = np.repeat(lo - (np.cumsum(size)-size), size) + np.arange(size.sum())
    # One unique bin = one phase and one physical cycle at that phase.
    keys, group, counts = np.unique(bins, return_inverse=True, return_counts=True)
    cycles = np.bincount(keys % N, minlength=N)
    weights = 1. / (counts[group] * cycles[bins % N])
    return csr_matrix((weights, (bins % N, indices)), shape=(N, len(x))), cycles


def event_means(x, width, center, loss):
    ids = np.rint(x-center).astype(int)
    use = np.abs(x-center-ids) <= width/2
    cyc, inv, counts = np.unique(ids[use], return_inverse=True, return_counts=True)
    return cyc, counts, np.bincount(inv, weights=loss[use])/counts


def assess(r, d):
    x = d.turns.to_numpy()
    width = r.koi_duration/(24*r.koi_period)
    assert 0 < width < 1
    flux = d.flux.to_numpy()
    # Use the last accepted observation. The linear ephemeris has no published covariance here.
    sigma = 24*np.hypot(r.koi_time0bk_err1, x.max()*r.koi_period_err1)
    timing = sigma <= .5*r.koi_duration
    info = dict(koi=r.kepoi_name, timing_hours=sigma, timing=timing, n=len(x),
                n_g=sum(d.filtercode == 'zg'), n_r=sum(d.filtercode == 'zr'))
    injections = []
    window = []
    # Uniform j/256 injections have only 16 distinct offsets on the 1/2000 grid.
    for rem in range(16):
        base = rem/256
        kernel, cycles = scan(x, width, base)
        good = cycles >= 3
        tested = int(good.sum())
        observed = kernel @ (1-flux)
        for k in range(16):
            j = 125*k
            center = base+j/N
            enough = good[j] and tested >= 201
            cyc, nobs, losses = event_means(x, width, center, 1-flux)
            assert len(cyc) == cycles[j]
            if len(cyc):
                assert np.isclose(losses.mean(), observed[j])
            if rem == k == 0:
                p = (observed[good] >= observed[j]-1e-14).mean() if enough else np.nan
                pos = int(sum(losses > 0))
                info.update(supported_phases=tested, cycles=len(cyc), positive=pos, inside=nobs.sum(),
                            mean_loss=losses.mean() if len(cyc) else np.nan, rank=p,
                            passed=bool(timing and pos >= 2 and p <= .05/13))
                window = [dict(koi=r.kepoi_name, cycle=c, observations=n, loss=l)
                          for c, n, l in zip(cyc, nobs, losses)]
            if enough:
                # A fractional loss multiplies the observed flux within the injection only.
                idx = kernel.indices[kernel.indptr[j]:kernel.indptr[j+1]]
                masked = np.zeros(len(x))
                masked[idx] = flux[idx]
                response = kernel @ masked
            for kind, depth in [('catalog', r.koi_depth*1e-6), ('five_percent', .05)]:
                passed = False
                if enough:
                    scores = observed + depth*response
                    rank = (scores[good] >= scores[j]-1e-14).mean()
                    positive = np.count_nonzero(losses + depth*(1-losses) > 0)
                    passed = rank <= .05/13 and positive >= 2
                injections.append(dict(koi=r.kepoi_name, model=kind, coverage=bool(enough),
                                       rank_and_sign=passed, full=passed and timing))
    return info, window, injections


def main():
    test, samples, sims = [], [], []
    for r in pd.read_csv(ROOT/'kepler.csv').query('ground').itertuples():
        d = measurements(r)
        if d is None:
            result = dict(koi=r.kepoi_name, n=0, passed=False)
            a = [dict(koi=r.kepoi_name, model=s, coverage=False, rank_and_sign=False, full=False)
                 for s in ('catalog','five_percent') for j in range(256)]
        else:
            result, events, a = assess(r, d)
            samples.extend(events)
        test.append(result)
        sims.extend(a)
    results = pd.DataFrame(test)
    power = pd.DataFrame(sims).groupby(['koi','model'], as_index=False).mean()
    for name, d in [('ground', results), ('cycles', pd.DataFrame(samples)), ('sensitivity', power)]:
        d.to_csv(ROOT/(name+'.csv'), index=False, float_format='%.11g')
    print(results.round(5).to_string(index=False))
    print(power.groupby('model')[['coverage','rank_and_sign','full']].mean())


if __name__ == '__main__':
    main()
