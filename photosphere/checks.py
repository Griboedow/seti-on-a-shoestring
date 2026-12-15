"""Verify sample integrity, independent arithmetic and local snapshot completeness."""
from sample import A, B, ROOT, REPO, SCR, old, standards, save, np, pd, sys
import re
import hashlib
from atlas import patch
from atmosphere import channels, mean_flux, BANDS


def basic():
    controls = set(standards().id.iloc[1:])
    assert len(controls)==20 and not controls.intersection(old()+[B,A])
    q = pd.read_csv(ROOT/'read_modes.csv', dtype={'id':str,'rd_flg':str})
    assert set(q.id) == controls.union(old()+[A,B])
    assert (q[q.id.isin(controls)].rd_flg.str[-1]=='2').all()
    s = pd.read_csv(ROOT/'scans.csv')
    assert set(s.scan)=={37,38} and len(s)==6
    ks = s[s.band=='k']
    assert ks.iloc[0].mag==q[q.id==B].k_m.item()
    assert np.ptp(ks.mag)<.005
    z = pd.read_csv(ROOT/'held_out.csv', dtype={'id':str})
    assert z.id.is_unique and len(z)==1000 and not set(z.id).intersection(q.id)
    held = z.RP_W3_delta.dropna()
    row = pd.read_csv(ROOT/'validation.csv').query("mode=='optical600' and estimate=='RP_W3' and cut=='available'").iloc[0]
    assert (held >= row.two_source_resid).sum()==row.count_as_high_two_source
    assert len(held)==row.n
    assert abs(row.two_source+2.5*np.log10(pd.read_csv(REPO/'companion'/'robust.csv').iloc[0].star)-7.321)<1.e-7
    # A tilted background cancels, including the edge of a cropped image.
    y,x = np.mgrid[:60,:60]
    cal = np.exp(-.5*((x-18.9)**2+(y-32.4)**2)/1.2**2)*500.
    y0 = np.sin(x*.71 + y*1.35)*.1
    a = patch(cal+y0,18.9,32.4)
    b = patch(cal+y0+.3*x-.7*y+230,18.9,32.4)
    np.testing.assert_allclose(a['sum4'],b['sum4'],rtol=1.e-10)
    # Both passband implementations preserve a constant Fnu exactly.
    axis = np.geomspace(.20,50.,50000)
    f = np.full_like(axis,12.345)
    for band in BANDS:
        np.testing.assert_allclose(mean_flux(axis,f,band), f[0],rtol=1.e-10)
    np.testing.assert_allclose(channels(axis,f,[4.45,4.7,4.98],[.035,.037,.036]),f[0],rtol=1.e-10)
    print('Sample separation, W3 normalization, aperture and spectrum arithmetic verified')


def d6():
    tasks = pd.read_csv(ROOT/'selection.csv', dtype={'id':str})
    frames = pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
    assert not tasks.duplicated(['id','obs_id']).any()
    assert tasks.key.is_unique and tasks.groupby('id').size().max()<=18
    assert set(tasks.id)==set(standards().id.iloc[1:]) and set(tasks.key)==set(frames.key)
    df = tasks.merge(frames,on=['id','key','obs_id','release','det'],validate='one_to_one')
    assert len(df)==len(tasks) and (df.det==6).all()
    q = frames[frames.wave.between(4.45,4.98)&frames.accepted]
    n = q.groupby('id').size()
    ids = set(n[n>=7].index)
    scores = pd.read_csv(ROOT/'comparison.csv')
    loo = pd.read_csv(ROOT/'omitted.csv',dtype={'id':str})
    for a in scores.itertuples():
        sub = loo[(loo['mode']==a.mode)&(loo.anchor==a.anchor)]
        if a.mode=='main' and a.anchor in ['RPmag','Ksmag']:
            assert set(sub.id)==ids
        assert sub.id.is_unique and a.controls==len(sub) and B not in set(sub.id)
        assert a.high_rank==1+(sub.ratio>=a.ratio).sum()
        assert a.as_low_injected==(sub.injected<=a.ratio).sum()
        assert a.n>=7 and a.predicted600>1.
    early = pd.read_csv(ROOT/'predictions.csv')
    later = pd.read_csv(ROOT/'atmosphere_summary.csv')
    for col in early:
        if early[col].dtype.kind in ('i','f'):
            np.testing.assert_allclose(early[col],later[col],rtol=1.e-8)
        else:
            assert early[col].equals(later[col])
    print('D6 exposure support, omitted controls, ranks and pre-comparison forecasts verified')


def snapshot(exact=False):
    for file in ['infrared_inputs','grid_inputs','xp_inputs','gaia_inputs','mode_inputs','manifest']:
        q = pd.read_csv(ROOT/(file+'.csv'))
        assert q.url.str.startswith('https://').all()
        for r in q.itertuples():
            path = SCR/'d6'/(r.key+'.fits') if file=='manifest' else SCR/r.name
            assert path.is_file()
            if exact:
                assert path.stat().st_size==r.size
                assert hashlib.sha256(path.read_bytes()).hexdigest()==r.sha256
    for p in ROOT.glob('*.md'):
        for target in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8')):
            if not target.startswith('https://'):
                assert (ROOT/target.split('#',1)[0]).is_file(),target
    print('Cached files and documentation links verified', '(exact hashes)' if exact else '')


if __name__ == '__main__':
    basic()
    if '--basic' not in sys.argv:
        d6()
        snapshot('--snapshot' in sys.argv)
