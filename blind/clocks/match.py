"""Cross-check fixed ephemerides. A catalog match is a possible source only."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, search_around_sky
from astropy.time import Time
import astropy.units as u
from archive import ROOT, SCR


def compare(k, g, offset):
    left = SkyCoord(k.ra.to_numpy(), k.dec.to_numpy() + offset/60, unit='deg')
    right = SkyCoord(g.ra.to_numpy(), g.dec.to_numpy(), unit='deg')
    a, b, dist, _ = search_around_sky(left, right, 30*u.arcsec)
    rows = []
    for i, j, sep in zip(a, b, dist.arcsec):
        x = k.iloc[i]
        # Retrieve the 64-bit identifier from the column, never a float row.
        y = g.iloc[j]
        p = x.koi_period
        pg = 1/y.frequency
        ref = Time(2455197.5, y.reference_time, format='jd', scale='tcb').tdb.jd
        factor = min((.5, 1., 2.), key=lambda n: abs(pg/(p*n)-1))
        err = pg/(p*factor) - 1
        row = dict(koi=x.kepoi_name, group=x.group, shift_arcmin=offset,
                   source_id=g.source_id.iloc[j], distance_arcsec=sep, ratio=factor,
                   rel_error=err, period_days=pg, ranking=y.global_ranking)
        for tag, shift in (('pred', 0), ('quarter', .25)):
            epoch = x.koi_time0bk + 2454833. + shift*p
            t = epoch + np.rint((ref-epoch)/p) * p
            phases = [(t-ref)/pg]
            if factor == 2:
                phases.append((t+p-ref)/pg)
            ecl = [y.derived_primary_ecl_phase, y.derived_secondary_ecl_phase]
            delta = [abs((ph-e+.5) % 1 - .5) for ph in phases for e in ecl if np.isfinite(e)]
            row[tag+'_phase'] = min(delta, default=np.nan)
            row[tag+'_pass'] = abs(err) <= .0005 and row[tag+'_phase'] <= .05
        rows.append(row)
    return rows, b


def main():
    k = pd.read_csv(ROOT/'kepler.csv')
    g = pd.read_csv(SCR/'gaia.csv')
    assert g.source_id.is_unique
    rows, which = [], []
    for m in (0, 2):
        pairs, indices = compare(k, g, m)
        rows.extend(pairs)
        which.extend(indices)
    g.iloc[np.unique(which)].sort_values('source_id').to_csv(ROOT/'gaia.csv', index=False)
    d = pd.DataFrame(rows).sort_values(['shift_arcmin','koi','distance_arcsec'])
    d.to_csv(ROOT/'pairs.csv', index=False, float_format='%.11g')
    for s, t in d.groupby('shift_arcmin'):
        print(s, t.groupby(['group']).koi.nunique(), t.groupby('group')[['pred_pass','quarter_pass']].sum())
    a = d[(d.group != 'secondary') & d.pred_pass & d.shift_arcmin.eq(0)]
    print(a[['koi','group','source_id','distance_arcsec','rel_error','pred_phase','ratio']].round(6).to_string(index=False))
    print(d[(d.group == 'primary') & (d.shift_arcmin==0)].sort_values('distance_arcsec').head(9)[['koi','distance_arcsec','rel_error','pred_phase']].round(6).to_string(index=False))


if __name__ == '__main__':
    main()
