"""Offline cross-checks of color bounds, cohorts and reproducibility on stored stars."""
from math import log10
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from annulus import table
from catalog import ROOT, SCR
from measure import VEIL, FMT, limits, measure


def verify():
    e = limits()
    assert e.to_csv(index=False, float_format=FMT) == (ROOT/'limits.csv').read_text()
    original = pd.read_csv(VEIL/'depths.csv')
    raw = original[(original.star=='direct') & ~original.halo & (original.origin=='depth')]
    np.testing.assert_allclose(e.nominal, [-2.5*log10(1-x) for x in raw.dilution], atol=1e-8)
    np.testing.assert_allclose(e.groupby('band').stress.max(), [.51974,.501633], atol=1e-6)
    p, o = table('peers'), table('outer')
    for key in ('source_id','designation'):
        assert pd.concat([p,o])[key].is_unique
    t = p.iloc[0]
    assert t.cc_flags == 'hh00' and t.offset < 1 and t.sep < .03
    assert p.offset.max() <= .4*3600 and p.offset.iloc[1:].min() >= 15
    assert o.offset.between(.41*3600, .8*3600).all()
    assert (o.bp_rp-t.bp_rp).abs().max() <= .05
    stars = pd.concat([p.iloc[1:],o])
    assert (stars.bp_rp-t.bp_rp).abs().max() <= .20
    assert (stars.phot_g_mean_mag-t.phot_g_mean_mag).abs().max() <= 1.2
    assert stars.parallax.between(-.4,.8).all() and (stars.ruwe < 1.4).all()
    assert (stars.ext_flg==0).all() and (stars.nb==1).all() and (stars.sep<=1.5).all()
    for col in ('w1sigmpro','w2sigmpro'):
        assert stars[col].between(0,.1,inclusive='neither').all()
    for tag, n in [('00',100), ('hh',32)]:
        group = o[o.cc_flags.str[:2]==tag]
        assert len(group) == n
        stats, trials = measure(pd.concat([p.iloc[:1],group]), e, outer=True)
        for key, frame in [('outer_budget',stats), ('outer_controls',trials)]:
            saved = pd.read_csv(ROOT/f'{key}.csv', dtype={'flags':str})
            view = saved[saved['flags']==tag].drop(columns='flags')
            pd.testing.assert_frame_equal(frame, view.reset_index(drop=True))
        assert stats.tension.all() and not stats.bluer.any()
        assert trials.groupby('injection').both.sum().to_dict() == {
            'unchanged':99 if tag=='00' else 32, 'stress':0 if tag=='00' else 1, 'nominal':0}
    stats, trials = measure(p,e)
    assert (stats.tension == (stats['size']==50)).all() and not stats.bluer.any()
    pd.testing.assert_frame_equal(stats, table('budget'))
    pd.testing.assert_frame_equal(trials, table('controls'))
    print('Verified two event bounds per visit, 232 comparison stars and 846 paired color trials.')
    for row in pd.concat([table('sources'), table('outer_sources')]).itertuples():
        file = SCR/row.name
        if file.exists() and sha256(file.read_bytes()).hexdigest() != row.sha256:
            print('Different raw bytes, check catalog response ordering and provenance:', row.name)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    verify()
