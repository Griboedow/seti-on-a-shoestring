"""Verify derived products from saved public tables, without network access."""
from pathlib import Path
import re
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
ID = '6790307118467895040'


def read(name):
    return pd.read_csv(ROOT/(name+'.csv'),dtype={'id':str,'gaia':str,'Source':str})


def angular():
    v = read('vista_index')
    assert len(v)==9 and v.dp_id.nunique()==9 and (v.kind=='paw').sum()==6
    j = read('joint_angles')
    assert not j.duplicated(['gaia','angle']).any()
    s = read('joint_scores').set_index('selection')
    for label,bands in [('all',list('grizy')+['Y','J','Ks']),('red',list('izy')+['Y','J','Ks']),
                        ('ps1',list('grizy')),('vista',['Y','J','Ks'])]:
        h = j.dropna(subset=bands).copy()
        h['value'] = h[bands].mean(axis=1)
        b = h[h.gaia==ID]
        measured = b[b.angle==0].value.item()
        null = h[h.gaia!=ID]
        assert len(b)==60 and len(null)==s.loc[label,'n_all']
        assert (b.value>=measured).sum()==s.loc[label,'angular_rank']
        assert (null.value>=measured).sum()==s.loc[label,'all_angles_ge']
        assert (null.groupby('gaia').value.max()>=measured).sum()==s.loc[label,'any_per_star_ge']
    maps = read('residual_maps')
    z = read('old_cost')
    for key in ['PS1_red','VISTA']:
        top = maps.loc[maps[key].idxmax()]
        ref = z[z.reference==key]
        assert (ref.east==top.east).all() and (ref.north==top.north).all()
    assert (z.cost>z.cost_at_star).all()
    print('Optical and near-infrared checks passed')


def motion():
    from motion import solve
    g = read('legacy_epochs')
    v = read('independent_epochs')
    expected = read('motion_summary')
    assert g.shape[0]==19*16*2 and v.shape[0]==18*16*2
    assert len(read('epoch_inputs'))==32
    for r in expected.itertuples():
        t, timeline, stars = solve(g[g.band==r.band],v[v.band==r.band],r.band,r.sample)
        for label in t:
            if label!='sample':
                assert np.isclose(t[label],getattr(r,label),atol=1.e-7),label
        assert r.n_good==16 and r.closer_projection and r.closer_moving and r.within_four_pct
    wide = read('tile_tests').query("field=='flux' and selection=='factor2'")
    assert len(wide)==115 and wide.is_b.sum()==1
    assert (wide.least_joint<=wide[wide.is_b].least_joint.item()).sum()==7
    print('Motion and reallocation checks passed')


def image():
    x = read('w2_image_tests')
    summary = read('w2_image')
    for r in summary.itertuples():
        sel = x[x['mode']==r.mode]
        t = sel[np.isclose(sel.injected,r.injected)]
        assert len(t)==96 and t.name.nunique()==96 and t.fold.nunique()==5
        assert t.is_b.sum()==1 and np.isclose(t.loc[t.is_b,'measured'].item(),r.measured_B)
        point = sel[sel.is_b & (sel.injected==0)].measured.item()
        controls = t.loc[~t.is_b,'measured']
        assert (controls<=point).sum()==r.controls_le_B
        assert np.allclose(controls.quantile([.05,.5,.95]),[r.p05,r.median,r.p95])
    assert read('w2_stars').Source.nunique()==96
    m = read('w2_motion')
    z = read('w2_leave_out')
    for r in m[m.local_controls==17].itertuples():
        g = z[(z.test==r.test)&(z.free_offset==r.free_offset)]
        assert len(g)==96 and np.isclose(g.loc[g.is_b,'beta'].item(),r.beta)
        assert (g.loc[~g.is_b,'beta']>=r.beta).sum()==r.higher
    assert read('w2_halo').halo_above_nominal.sum()==305
    q = read('w2_primary').query("halo!='median'")
    assert list(q.groupby('injected').n_higher_B.sum())==[135,1911]
    print('Deep W2 injection and astrometry checks passed')


def spectral():
    plan = read('selection')
    manifest = read('manifest')
    data = read('photometry')
    forced = read('forced')
    assert len(plan)==len(manifest)==len(data)==129
    assert len(forced)==849
    assert plan.key.is_unique and manifest.key.is_unique and data.key.is_unique and forced.key.is_unique
    assert set(plan.key)==set(manifest.key)==set(data.key)==set(forced.loc[forced.id==ID,'key'])
    assert not plan.duplicated(['release','det','obs_id']).any()
    assert manifest.sha256.str.fullmatch('[a-f0-9]{64}').all() and manifest.sha256.is_unique
    assert (data.id==ID).all() and (plan.id==ID).all()
    assert (forced.accepted==((forced.n_good>=23)&(forced.retained>=.90))).all()
    valid = data[data.accepted]
    assert (valid.snr>30).all() and (valid.core>.90).all()
    assert np.allclose(valid.flux/valid.snr,valid.err_mJy)
    assert np.allclose(valid.flux*10**(.4*(10.630-8.176)),valid.mJy)
    injected = read('injected')
    assert not injected.duplicated(['key','temp','position']).any()
    assert (injected.groupby('key').size()==12).all()
    assert set(valid.key).issubset(set(injected.key))
    for label, src, method in [('',data,'free'),('forced_',forced,'forced')]:
        spectra = read(label+'spectra')
        summary = read(label+'summary')
        loo = read(label+'loo')
        tests = read(label+'tested')
        assert not loo.duplicated(['id','det']).any()
        assert set(loo.id)==set(forced.loc[forced.id!=ID,'id'])
        assert spectra.key.is_unique and np.allclose(spectra.measured/spectra.photosphere,spectra.ratio)
        assert np.allclose(src.set_index('key').loc[spectra.key,'flux'],spectra.measured)
        for r in summary[summary.version=='primary'].itertuples():
            bounds = (3.90,4.35) if r.det==5 else (4.45,4.98)
            sample = src[(src.id==ID)&src.accepted&(src.release==r.release)&
                         (src.det==r.det)&src.wave.between(*bounds)]
            assert len(sample)==r.n
            if len(sample)<7:
                assert np.isnan(r.ratio)
                continue
            q = spectra[(spectra.det==r.det)&(spectra.release==r.release)]
            assert set(q.key)==set(sample.key) and np.isclose(q.ratio.median(),r.ratio)
            c = loo[loo.det==r.det]
            assert len(c)==r.controls and 1+(c.ratio>=r.ratio).sum()==r.high_rank
            preds = tests[(tests.det==r.det)&(tests.release==r.release)]
            assert len(preds)==8 and np.allclose(preds.observed_ratio,r.ratio)
            for z in preds.itertuples():
                assert (c['injected_'+str(z.temp)]<=r.ratio).sum()==z.controls_at_or_below
        colours = read('spx_ratios')
        for r in colours[colours.method==method].itertuples():
            q = tests[(tests.release==r.release)&(tests.temp==r.temp)].set_index('det')
            assert np.isclose(q.loc[6,'ratio']/q.loc[5,'ratio'],r.prediction)
            assert np.isclose(q.loc[6,'observed_ratio']/q.loc[5,'observed_ratio'],r.observed)
    sites = read('mock_sites')
    mocks = read('mock_results')
    assert len(sites)==12 and (sites.nearest>=18.).all() and set(mocks.angle)==set(sites.angle)
    assert len(mocks)==12*4*7 and not mocks.duplicated(['angle','kind','release','det']).any()
    assert (mocks.free_n<=mocks.n).all() and (mocks.forced_n<=mocks.n).all()
    assert mocks.loc[mocks.free_n<7,'free_ratio'].isna().all()
    assert mocks.loc[mocks.forced_n<7,'forced_ratio'].isna().all()
    anchors = read('anchors')
    primary = read('summary').query("version=='primary'")
    linked = anchors[anchors.band=='Ks'].merge(primary,on=['release','det'],suffixes=('_anchor','_base'))
    assert len(linked)==4 and np.allclose(linked.ratio_anchor,linked.ratio_base,atol=.0002)
    paired = read('pair_angles')
    for r in read('pair_summary').itertuples():
        g = paired[(paired.release==r.release)&(paired.det==r.det)&
                   (paired['mode']==r.mode)&(paired.position==r.position)]
        assert len(g)==g.angle.nunique()==24
        assert np.isclose(g.loc[g.angle==0,'ratio'].item(),r.ratio)
        assert 1+(g.loc[g.angle!=0,'ratio']>=g.loc[g.angle==0,'ratio'].item()).sum()==r.rank
    for name in ['tilt','shape']:
        controls = read(name+'_controls')
        for r in read(name+'_summary').itertuples():
            u = controls[controls.det==r.det] if name=='shape' else controls[controls.method==r.method]
            if name=='shape':
                g = u[u.position==r.position]
                metric = g.ratio
            else:
                g = u[(u.scope==r.scope)&(u.temp==r.temp)]
                metric = g.amplitude
            obs = metric[(g.id==ID)&(g.release==r.release)].item()
            comp = metric[g.id!=ID]
            assert r.controls==len(comp)==20 and (comp>=obs).sum()==r.higher
            if name=='tilt':
                assert (comp+1<=obs).sum()==r.full_le
    print('SPHEREx exposures, spectral scores and injection checks passed')


def coeval():
    s = read('coeval_sources')
    assert len(s[s.clean & (s.Source==ID)])==10
    m = read('coeval_images')
    prev = read('../companion/individual').rename(columns={'scan':'scan_id'})
    matched = m[m.Source==ID].merge(prev,on=['scan_id','band'],suffixes=('_new','_old'),validate='one_to_one')
    assert len(matched)==20 and np.allclose(matched.star_new,matched.star_old,atol=1.e-7)
    q = read('coeval_controls')
    t = read('coeval_target')
    stress = read('coeval_stress')
    ap = read('coeval_apertures')
    core = ap[(ap.Source==ID)&(ap.band==2)&(ap.nearest_mask<2)]
    assert set(core.scan_id)=={'04197b','04200a','04205b'}
    assert ap[(ap.Source==ID)&(ap.band==2)].r2.notna().sum()==6
    names = {'image_over_A':'two','single_over_A':'single','mixed':'mixed','catalogue':'catalogue'}
    for row in read('coeval_summary').itertuples():
        b = t[(t.method==row.method)&(t.field_corrected==row.field_corrected)]
        assert len(b)==10 and np.isclose(np.corrcoef(b.rel2,b.rel3)[0,1],row.r,atol=1.e-6)
        c = q[(q.method==row.method)&(q.field_corrected==row.field_corrected)&
              (q.n>=row.min_visits)&(q.delta_w2.abs()<=row.width)]
        assert c.Source.nunique()==len(c)==row.n
        assert (c.r>=c.paired_B).sum()==row.higher
        assert (c.trend_removed>=c.trend_removed_B).sum()==row.detrended_higher
        if row.width==1 and row.min_visits==6 and row.method in names:
            var = 'standard' if row.field_corrected else 'uncalibrated'
            check = stress[(stress.method==names[row.method])&(stress.variant==var)].iloc[0]
            assert np.isclose(check.r,row.r) and check.pairs==row.n and check.higher==row.higher
            if row.field_corrected:
                z = b[~b.scan.isin(core.scan_id)]
                u = stress[(stress.method==names[row.method])&(stress.variant=='clean_core')].iloc[0]
                assert np.isclose(np.corrcoef(z.rel2,z.rel3)[0,1],u.r,atol=1.e-6)
    print('Original WISE fits and simultaneous field tests passed')


def links():
    for p in ROOT.glob('*.md'):
        for link in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8')):
            if link.startswith(('https://','http://','#')):
                continue
            assert (ROOT/link.split('#')[0]).exists(),link
    print('Local report links resolve')


if __name__ == '__main__':
    angular()
    motion()
    image()
    spectral()
    coeval()
    links()
