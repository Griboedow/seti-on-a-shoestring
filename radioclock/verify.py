"""Cross-check a forecast with linear programming and reproduce the disk flux."""
import sys
import numpy as np
import pandas as pd
from scipy.optimize import linprog

from forecast import HERE, bjd, clocks, datasets, cos_limits, feasible


def check():
    windows = pd.read_csv(HERE/'windows.csv')
    bounds = pd.read_csv(HERE/'bounds.csv')
    assert set(windows.month) == set(range(1,13))
    assert windows.min_sun.min() > 35 and windows[['trough_alt','crest_alt']].min().min() > 30
    for part in ('trough','crest'):
        np.testing.assert_allclose(bjd(windows[part+'_utc']),windows[part+'_bjd'],atol=1.e-7,rtol=0.)
    ref, draws, _, _ = clocks()
    np.testing.assert_allclose(windows.crest_bjd-windows.trough_bjd,ref.period.iloc[0]/2,
                               rtol=0.,atol=1.1e-7)
    for name,times,low,high in datasets():
        _, _, lo, hi = cos_limits(draws,times)
        ok, a, b = feasible(lo,hi,low,high)
        stride = 1 if '--full' in sys.argv else 101
        for j in np.union1d(np.flatnonzero(~ok),np.arange(0,len(lo),stride)):
            A = [[1,x] for x in lo[j]] + [[-1,-x] for x in hi[j]] + [[-1,1]]
            for cost, limit in [(1,a[j]),(-1,b[j])]:
                result = linprog([0,cost],A_ub=A,b_ub=np.r_[high,-low,0])
                assert result.success == ok[j]
                if ok[j]:
                    np.testing.assert_allclose(limit,result.x[1],rtol=1e-7)
        # Directly sample both planned windows, including endpoints, for each clock.
        d = draws[ok]
        for margin in (15,30,60):
            q = bounds[(bounds.reduction==name)&(bounds.clock=='draws')&(bounds.minutes==margin)]
            for w in windows.itertuples():
                t = np.array([w.trough_bjd,w.crest_bjd])[:,None]+np.linspace(-1,1,33)*margin/1440
                x = (t[None]-d.epoch.to_numpy()[:,None,None])/d.period.to_numpy()[:,None,None]
                y = np.cos(2*np.pi*(x-d.combined_W2.to_numpy()[:,None,None]))
                r = q[q.month==w.month].iloc[0]
                assert r.total == len(draws) and r.feasible == ok.sum()
                delta = y[:,1].min(axis=1)-y[:,0].max(axis=1)
                expected = np.minimum(delta*a[ok],delta*b[ok])
                assert abs(r.min_rise-expected.min()) < .003
    disks = pd.read_csv(HERE/'disks.csv')
    omega = np.pi*(disks.R_1e12_km*1000/(16.28*3.08567758e16))**2
    intensity = 2*1.380649e-23*1e12*(disks.ghz*1e9/299792458)**2
    np.testing.assert_allclose(intensity*omega/1e-29, disks.delta_mjy)
    cases = pd.read_csv(HERE/'shells.csv')
    assert cases.fraction_lobe.max() < 1 and cases.Tb_WD.min() > 1e12
    np.testing.assert_allclose(cases.polar_MG*1e6/cases.R_over_WD**3,cases.field_G)
    np.testing.assert_allclose(cases.Tb_WD/cases.R_over_WD**2,cases.Tb_shell)
    print('Checked window times, signed contrast, feasible amplitudes, disk flux and dipole scales.')


if __name__ == '__main__':
    check()
