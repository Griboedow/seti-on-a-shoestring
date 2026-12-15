"""Verify the frozen observation, empirical comparison and model translation."""
from pathlib import Path
import re
import json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent

def run():
    f=pd.read_csv(ROOT/'frames.csv')
    assert f.access_url.is_unique and f.t_min.is_unique and f.obs_id.nunique()==1
    assert f.t_exptime.value_counts().to_dict()=={1.57:2,2.62:14,10.49:28}
    p=pd.read_csv(ROOT.parent/'phase'/'spitzer.csv')
    assert set(p.frame)==set(f.access_url.str.split('/').str[-1])
    assert p.loc[p.exposure_s==2.62,'phase'].between(.187,.190).all()
    archives=pd.read_csv(ROOT/'products.csv')
    assert len(archives)==43 and archives.access_url.is_unique
    assert archives.access_url.str.startswith('https://irsa.ipac.caltech.edu/data/SPITZER/').all()
    m=json.loads((ROOT/'measurement.json').read_text())
    primary=next(k for k in m if 'M1' in k)
    assert abs(m[primary]['flux_mJy']-8.222)<.003
    assert abs(m[primary]['scale_mJy']-.639)<.003 and m[primary]['Nsky']==71
    assert m['bcd']['n']==14 and abs(m['bcd']['median']-8.11)<.01
    assert len(m['bcd']['largest_frame']['above_10_MJy_sr'])==2
    a=pd.read_csv(ROOT/'positions.csv')
    delta=a[a.file==primary].iloc[:2][['east','north']].diff().iloc[1]
    assert np.hypot(*delta)<.1
    n=pd.read_csv(ROOT/'neighbor.csv')
    assert n[n.angle==0].ratio.abs().max()<.01
    assert n[n.angle==0].injected_ratio.between(.22,.29).all()
    c=json.loads((ROOT/'control_summary.json').read_text())
    assert c['eligible']==1149 and c['controls']==34 and c['psf_0.1']['n']==14
    assert .32<c['psf_0.1']['fraction_above_median']<.33
    assert .29<c['ap_0.1']['fraction_above_median']<.30
    q=pd.read_csv(ROOT/'comparison.csv')
    assert np.allclose(q[q.band==24].scaled_residual,[1.072,-2.102],atol=.005)
    assert q[q.band==70].measurement_scale.min()>9
    coverage=pd.read_csv(ROOT/'coverage.csv')
    assert len(coverage)==12 and not coverage.n_rows.any()
    assert (ROOT/'spitzer.png').stat().st_size>100000
    links=re.findall(r'\]\(([^)]+)\)',(ROOT/'findings.md').read_text(encoding='utf-8'))
    assert all((ROOT/v).exists() for v in links if not v.startswith('https://'))
    print('Visit times, image photometry, injection, controls, predictions and local links verified.')

if __name__=='__main__':
    run()
