"""Verify the comparison ranks, held ratio, integration timing and Markdown tables."""
from read_archive import *
import re
def verify():
    md=(ROOT/'findings.md').read_text(encoding='utf-8')
    for href in re.findall(r'\]\(([^)]+)\)',md):
        if not href.startswith('http'):assert (ROOT/href.split('#')[0]).exists(),href
    p=pd.read_csv(ROOT/'validation.csv')
    assert len(p)==16
    for r in p.itertuples():
        line=next(l for l in md.splitlines() if l.startswith('| '+r.candidate.replace('mlc','MLc')+' |'))
        cols=line.split('|')
        assert cols[3 if r.mode=='linear' else 5].strip()==f'{r.higher:,} / {r.n:,}'
        assert np.isclose(r.adjusted,min(1.,16*r.higher/r.n))
    assert np.sum((p['mode']=='linear')&(p.adjusted<.05))==7
    a=pd.read_csv(ROOT/'anchor_test.csv')
    assert len(a)==6 and (a.top_shift==0).all() and (a.higher==1).all()
    np.testing.assert_allclose(a.fitted_hz*919/880,a.predicted_hz,rtol=0,atol=.000001)
    np.testing.assert_allclose(a.fitted_drift*919/880,a.predicted_drift,rtol=0,atol=1.e-10)
    assert (a.mid_error_hz.abs().dropna()<.13).all() and a.mid_error_hz.notna().sum()==3
    for r in a.itertuples():
        assert f'{r.predicted_hz:,.2f} | 1 / {r.trials:,} |' in md
    x=pd.read_csv(ROOT/'anchor_stack.csv')
    assert len(x)==4 and (x.higher==1).all() and (x.n==3968).all()
    i=pd.read_csv(ROOT/'injections.csv')
    assert i.groupby('peak_mad').recovered.sum().to_list()==[195,845,1024,1024]
    b=pd.read_csv(ROOT/'crosscheck.csv')
    assert len(b)==48 and b.time_delta_s.abs().max()<1.
    assert b.other_scan.nunique()==36
    for r in pd.read_csv(ROOT/'anchor_inputs.csv').itertuples():
        path=SCR/f'anchor{r.scan}.npz'
        if path.exists():
            with np.load(path) as g:assert hashlib.sha256(g['power'].astype('<f4').tobytes()).hexdigest()==r.sha256_power_ascending
    v=pd.read_csv(ROOT/'extension_test.csv')
    assert len(v)==24 and (v.mid_error_hz.abs()<2.836).sum()==9
    assert (v[v.scan%2==1]['rank']<.01).sum()==10
    b=pd.read_csv(ROOT/'bright.csv')
    assert len(b)==30 and b.mid_error_hz.abs().max()<.84 and (b.higher==1).sum()==26
    assert (b[b.scan%2==0].higher==1).all()
    print('Verified both track tables, frequency ratios, follow-ups, controls, scan identities and links.')
if __name__=='__main__':verify()
