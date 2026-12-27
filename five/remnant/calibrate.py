"""Refit the target with local W2 scan corrections and paired orbital draws."""
from pathlib import Path
import numpy as np
import pandas as pd
from persist import LABELS

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]


def estimate(visit, clocks, field):
    p, e, zero = (clocks[k].to_numpy()[:, None] for k in ['period','epoch','combined_W2'])
    # Recover cycle count from MJD and precise fractional part from the original
    # barycentric phases. The UTC-to-BJD difference is well below half a period.
    phase = visit.phase.to_numpy()
    cycle = np.rint((visit.mjd.to_numpy() + 2400000.5 - e[0])/p[0] - phase)
    dt = (cycle+phase)*p[0]
    assert np.abs(dt+e[0]-(visit.mjd.to_numpy()+2400000.5)).max() < .01
    theta = 2*np.pi*((dt + (e[0]-e))/p - zero)
    scale = visit[field].to_numpy()
    w = np.sqrt(visit.w.to_numpy())*scale
    a = np.stack([np.ones_like(theta), np.cos(theta), np.sin(theta),
                  np.cos(2*theta), np.sin(2*theta)], axis=2)*w[None,:,None]
    rhs = w*visit.y.to_numpy()/scale
    at = a.transpose(0,2,1)
    ok = np.linalg.cond(a) <= 10
    b = np.linalg.solve(at[ok] @ a[ok], at[ok] @ rhs[:,None])[:,:,0]
    answer = np.full(len(clocks), np.nan)
    answer[ok] = np.where(b[:,0] > 0, b[:,1]/b[:,0], np.nan)
    return answer


def main():
    clocks = pd.read_csv(PROJECT / 'epoch/fits.csv').query("mode=='joint' and band=='rv' and not elliptic")
    assert len(clocks) == 1
    rv = pd.read_csv(PROJECT / 'epoch/rv.csv.gz').query('converged and enough_scans')
    clocks = pd.concat([clocks,rv], ignore_index=True)
    target = pd.read_csv(PROJECT / 'floor/target.csv').sort_values('mjd')
    target['visit'] = target.mjd.diff().gt(10).cumsum()
    scans = target[target.visit>=2].merge(pd.read_csv(HERE / 'scales.csv'),
        on=['visit','scan_id'], how='left', validate='one_to_one')
    assert len(scans) == 289
    scans['raw'] = 1.
    primary = pd.read_csv(HERE/'coefficients.csv.gz').query('star==0 and order==2').set_index('visit')
    rows, values = [], []
    for field in ['raw','all','even','odd']:
        subset = scans if field=='raw' else scans[scans['n_'+field]>=10]
        for mode in ([field] if field=='raw' else ['raw',field]):
            name = field if mode==field else 'mask_'+field
            estimates = {}
            for v, block in subset.groupby('visit'):
                if len(block)<8:
                    continue
                draws = estimate(block, clocks, mode)
                if np.isfinite(draws[0]):
                    estimates[v] = draws
                    values.append(dict(method=name, visit=v, scans=len(block), cosine=draws[0]))
            if name=='raw':
                np.testing.assert_allclose([d[0] for d in estimates.values()],primary.cosine,atol=1e-10)
            groups = [[] for _ in LABELS]
            for v, draws in estimates.items():
                groups[2*int(v>=12)+v%2].append(draws)
            # If a design fails for a draw, count that draw as incomplete.
            means = np.array([np.mean(group, axis=0) if len(group)>=3 else
                              np.full(len(clocks),np.nan) for group in groups])
            low = means.min(axis=0)
            valid = low[1:][np.isfinite(low[1:])]
            interval = np.quantile(valid, [.025,.975]) if len(valid) else [np.nan]*2
            rows.append(dict(method=name, scans=len(subset), visits=len(estimates),
                             **dict(zip(LABELS,means[:,0])), minimum=low[0],
                             valid=len(valid), positive=sum(valid>0), q025=interval[0], q975=interval[1],
                             stable=(len(estimates)==21 and len(valid)==len(rv)
                                     and low[0]>0 and interval[0]>0)))
    table = pd.DataFrame(rows)
    table.to_csv(HERE/'calibration.csv', float_format='%.11g', index=False)
    pd.DataFrame(values).to_csv(HERE/'by_visit.csv', float_format='%.11g', index=False)
    print(table.round(6).to_string(index=False))


if __name__ == '__main__':
    main()
