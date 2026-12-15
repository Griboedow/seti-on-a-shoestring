"""Verify selection, registrations, thermal predictions and fixed-source injection."""
from pathlib import Path
import json
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parent

def run():
    d=pd.read_csv(ROOT/'scores.csv')
    p=d[d.primary]
    assert len(d)==549 and d.id.is_unique and d.id.dtype.kind=='i'
    assert d.detected.sum()==506 and len(p)==312 and not p.excess.any()
    assert (d.detected&d.excess).sum()==3
    assert ((p.delta4>=.25)&(p.z4>=3)).sum()==1
    assert (p.loc[(p.delta4>=.25)&(p.z4>=3),'id'].item()==5479222240596469632)
    m=pd.read_csv(ROOT/'neowise.csv')
    assert (m.track&m.clean).sum()==330
    f=pd.read_csv(ROOT/'late_fits.csv')
    stationary=f[f.angle==0]
    assert not stationary.duplicated(['scan','frame']).any()
    assert len(stationary)==24 and abs(stationary.ratio.median())<.005
    assert .03<stationary.injected_result.median()<.035
    assert len(pd.read_csv(ROOT/'late_grid.csv'))==81
    assert not (pd.read_csv(ROOT/'late_grid.csv')['median']>0).any()
    assert json.loads((ROOT/'lhs_summary.json').read_text())['two_band_T_K']==582
    assert (ROOT/'stellar_test.png').stat().st_size>50000
    times=pd.read_csv(ROOT/'orbital_frames.csv')
    assert len(times)==13 and times.scan.nunique()==12
    r=pd.read_csv(ROOT/'orbital_positions.csv')
    main=r[r.omit=='none']
    assert len(main)==3 and np.hypot(main.rel_east,main.rel_north).max()<1
    assert main.binary_aligned.between(.10,.12).all() and main.neighbor_aligned.abs().max()<.02
    assert r.loc[r.omit.isin(times.scan),'binary_aligned'].min()>.08
    assert (ROOT/'orbital_image.png').stat().st_size>50000
    print('Selection, thermal model, late measurements, injection and W3 localization verified.')

if __name__=='__main__':
    run()
