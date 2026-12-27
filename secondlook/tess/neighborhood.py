"""Forward projection of published Gaia eclipses to the TESS reference epoch."""
from astropy.coordinates import SkyCoord
from retrieve import ROOT, Time, np, pd


def nearby():
    g = pd.read_csv(ROOT/'models_sky.csv.gz')
    t = pd.read_csv(ROOT/'targets.csv').set_index('key_id')
    a = t.loc[g.key_id]
    left = SkyCoord(g.ra.to_numpy(),g.dec.to_numpy(),unit='deg')
    right = SkyCoord(a.ra.to_numpy(),a.dec.to_numpy(),unit='deg')
    g['arcsec'] = left.separation(right).arcsec
    g = g[g.arcsec<=120].sort_values(['key_id','arcsec','source_id'])
    assert not g.duplicated(['key_id','source_id']).any()
    g.to_csv(ROOT/'nearby.csv',index=False,float_format='%.15g')


def compare(g,t):
    d = g.merge(t[['key_id','toi','group','label','period','epoch','hours','ppm']],on='key_id')
    epoch = Time(2455197.5,d.reference_time.to_numpy(),scale='tcb',format='jd').tdb.jd
    elapsed = d.epoch - epoch
    d['timing_error'] = elapsed.abs()*d.frequency_error
    d['phase'] = (elapsed*d.frequency)%1
    ratio = (1/(d.frequency*d.period.where(d.period>0))).to_numpy()
    factors = np.array([.5,1.,2.])
    frac = ratio[:,None]/factors-1
    d['factor'] = factors[np.argmin(abs(frac),axis=1)]
    d['period_error'] = ratio/d.factor-1
    d['credible'] = ((d.frequency_error>0)&(d.timing_error<=.05)&(d.period>0)&
                     d[['derived_primary_ecl_phase','derived_secondary_ecl_phase']].notna().any(axis=1))
    d['period_ok'] = (d.period_error.abs()<=.0005)&d.credible
    def distance(x):
        return np.fmin(*[abs((x-d['derived_'+name+'_ecl_phase']+.5)%1-.5)
                         for name in ['primary','secondary']])
    d['gap'] = distance(d.phase)
    d['passed'] = d.period_ok & (d.gap<=.05)
    d['quarter'] = d.period_ok & (distance(d.phase+.25*d.period*d.frequency)<=.05)
    phase_tests = []
    for group in ('FA','FP'):
        a = d[d.period_ok & (d.group==group)]
        for j in range(1,257):
            ph = (a.phase + j/257)%1
            keep = np.fmin(*[abs((ph-a['derived_'+name+'_ecl_phase']+.5)%1-.5)
                             for name in ['primary','secondary']]) <= .05
            phase_tests.append(dict(group=group,offset=j/257,hits=a[keep].key_id.nunique()))
    return d, pd.DataFrame(phase_tests)


def report(d,control,t):
    for group in ['FA','FP']:
        b = t[t.group==group]
        a = d[d.group==group]
        print(group, len(b), (b.period>0).sum(), a.key_id.nunique(),
              *[a[a[k]].key_id.nunique() for k in ('credible','period_ok','passed','quarter')])
        h = a[a.passed]
        print('close,distant,multiple',h[h.arcsec<=2].key_id.nunique(),
              h[h.arcsec>2].key_id.nunique(),(h.groupby('key_id').size()>1).sum())
        print('rotations',control[control.group==group].hits.agg(['mean','min','max']).to_dict())
    a=d[d.group=='FA']
    print(a[a.period_ok | (a.arcsec<2)][['toi','source_id','arcsec','period_error','gap','timing_error','passed']].round(6).to_string(index=False))
    print(d[d.passed].groupby(['group','factor']).size())


if __name__ == '__main__':
    nearby()
    g=pd.read_csv(ROOT/'nearby.csv')
    t=pd.read_csv(ROOT/'targets.csv')
    d,control=compare(g,t)
    select = ['key_id','toi','group','label','source_id','arcsec','factor',
              'period_error','timing_error','phase','gap','credible','period_ok','passed','quarter']
    d[select].to_csv(ROOT/'pairs.csv',index=False,float_format='%.12g')
    control.to_csv(ROOT/'rotations.csv',index=False,float_format='%.12g')
    report(d,control,t)
