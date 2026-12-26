"""Recompute the selection and trial summaries and exercise read boundaries."""
import numpy as np
import pandas as pd

from excess import decision, ROOT, targets, paired, local_estimate
from simulate import envelope
from timing import timed


def check_tables():
    peaks = pd.read_csv(ROOT/'peaks.csv')
    controls = pd.read_csv(ROOT/'controls.csv')
    coverage = pd.read_csv(ROOT/'coverage.csv')
    assert (coverage.peaks.sum(), coverage.kept.sum()) == (247, 242)
    assert len(peaks) == coverage.kept.sum()
    assert (peaks.amplitude >= 8*peaks.noise).all()
    np.testing.assert_allclose(peaks.missing/peaks.amplitude, peaks.fraction)
    np.testing.assert_allclose(peaks.missing/peaks.noise, peaks.z)
    assert all(decision(r.missing,r.noise,r.amplitude)==r.sign for r in peaks.itertuples())
    assert len(controls)==1423 and (abs(controls.control-controls.cadence-30*controls.hour)<=2).all()
    assert abs(peaks.sign).sum()==0 and controls.sign.abs().sum()==1
    assert np.all(peaks.ref>=12)
    for name,file,key in [('trials.csv.gz','recovery.csv','portion'),
                          ('timing_trials.csv.gz','timing.csv','part')]:
        trials = pd.read_csv(ROOT/name)
        summary = pd.read_csv(ROOT/file)
        ids = ['tic','sector','cadence',key,'width']
        assert not trials.duplicated(ids).any()
        assert len(trials)==len(summary)*len(peaks)
        if key=='part':
            assert np.all(trials.one+trials.split+trials.boundary==trials.trials)
            assert np.all(trials.one_pass+trials.split_pass+trials.boundary_pass==trials.passed)
        table = trials.groupby([key,'width'])[list(summary.columns[2:])].sum().reset_index()
        pd.testing.assert_frame_equal(table,summary)
    return controls.loc[controls.sign!=0].iloc[0]


def check_fluence():
    samples = np.array([-.01,.02,.08,.04,.03,.01])
    np.testing.assert_allclose(envelope(samples,0.,1).mean(axis=1),samples)
    phases = np.array([.05,.10,.95,.99])
    for part in [.3,.5]:
        y,split,boundary = timed(samples,part,2.,phases)
        np.testing.assert_array_equal(split,[False,True,False,True])
        np.testing.assert_array_equal(boundary,[False,False,False,True])
        np.testing.assert_allclose(y.mean(axis=(1,2)),samples.mean())


def control(group):
    for _,a,b in targets():
        if a.archive_tic!=group.tic or a.sector!=group.sector:
            continue
        f,s,idx,use,means,rate,residual,noise = paired(a,b)
        j,ok = s.ix(group.control)
        assert ok and use[j]
        baseline,amp,diff,n = local_estimate(s,j,use,means,residual)
        np.testing.assert_allclose(group.z,diff/noise)
        print('Offset control',j,'fast flags',f.q[idx[j]],'slow',s.q[j],
              'baseline fractions',amp/baseline,(amp-diff)/baseline)
        return
    raise AssertionError('missing control')


if __name__=='__main__':
    check_fluence()
    control(check_tables())
    print('Verified selections, energy conservation, boundary labels and trial counts.')
