"""Measure the pre-eclipse color budget and the leave-one-out sensitivity."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
VEIL = ROOT.parents[1] / 'transitfront/veil'
FMT = '%.10g'


def loss(m):
    return -np.expm1(-.4*np.log(10)*m)


def limits():
    depths = pd.read_csv(VEIL/'depths.csv')
    raw = depths[(depths.star == 'direct') & ~depths.halo & (depths.origin == 'depth')].copy()
    assert raw.groupby('band').size().tolist() == [3, 3]
    assert np.allclose(raw.dilution, 1-loss(raw.y)/loss(raw.forecast))
    raw['nominal'] = 2.5*np.log10(loss(raw.forecast)/loss(raw.y))
    raw['stress'] = 2.5*np.log10(loss(raw.y+.02+raw.stress_gap)/loss(raw.y+.02))
    assert np.all((raw.stress > 0) & (raw.nominal > raw.stress))
    return raw[['band','mjd','g','forecast','y','nominal','stress']]


def baseline():
    visits = pd.read_csv(VEIL/'visits.csv')
    good = visits[(visits.star == 'direct') & ~visits.halo]
    assert good.groupby('band').baseline.nunique().tolist() == [1,1]
    return good.groupby('band').baseline.first().to_numpy()


def budgets(values):
    med = np.median(values, axis=0)
    sigma = 1.4826*np.median(abs(values-med), axis=0)
    return med, sigma, np.maximum(3*sigma,.1)


def experiment(sample, required):
    results = []
    for i, peer in enumerate(sample):
        med, _, cut = budgets(np.delete(sample, i, axis=0))
        for mode, shift in [('unchanged', np.zeros(2)), ('stress', required.stress.to_numpy()),
                            ('nominal', required.nominal.to_numpy())]:
            excess = peer+shift-med
            delta = required.stress.to_numpy()-excess
            results.append(dict(size=len(sample), peer=i+1, injection=mode, excess1=excess[0],
                                excess2=excess[1], tension1=delta[0]>cut[0],
                                tension2=delta[1]>cut[1], both=(delta>cut).all()))
    return results


def measure(peers, limits, outer=False):
    target = peers.iloc[0]
    assert target.target and target.source_id == 2079858258356163200
    assert 20 <= len(peers)-1 <= 100 and not peers.target.iloc[1:].any()
    assert outer or peers.clean.iloc[1:].all()
    assert peers.iloc[1:].distance.is_monotonic_increasing
    assert (peers.sep <= 1.5).all()
    assert peers.source_id.is_unique and peers.designation.is_unique
    colors = peers.phot_g_mean_mag.to_numpy()[:,None]-peers[['w1mpro','w2mpro']].to_numpy()
    required = limits.groupby('band')[['nominal','stress']].max()
    controls = colors[1:]
    summary, trials = [], []
    sizes = [len(controls)] if outer else [len(controls), len(controls)//2]
    for n in sizes:
        sample = controls[:n]
        med, sigma, cut = budgets(sample)
        for label, obs in [('AllWISE',colors[0]), ('NEOWISE',target.phot_g_mean_mag-baseline())]:
            excess = obs-med
            gap = required.stress.to_numpy()-excess
            for i in range(2):
                summary.append(dict(size=n, catalog=label, band=i+1, color=obs[i],
                                    peer=med[i], robust_sigma=sigma[i], cut=cut[i], excess=excess[i],
                                    required=required.nominal.iloc[i], stress=required.stress.iloc[i],
                                    max_star_color=obs[i]-required.stress.iloc[i],
                                    bluer=(sample[:,i] <= obs[i]-required.stress.iloc[i]).sum(),
                                    gap=gap[i], tension=gap[i]>cut[i]))
        trials.extend(experiment(sample, required))
    return pd.DataFrame(summary), pd.DataFrame(trials)


def main():
    peers = pd.read_csv(ROOT/'peers.csv', dtype={'cc_flags':str})
    lim = limits()
    stats, probes = measure(peers, lim)
    print(lim.to_string(index=False))
    print(stats.to_string(index=False))
    print(probes.groupby(['size','injection']).both.agg(['size','sum']))
    for name, data in [('limits', lim), ('budget',stats), ('controls',probes)]:
        data.to_csv(ROOT/f'{name}.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
