"""Disjoint optical controls, including references with the target's halo flags."""
import argparse
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

from catalog import ROOT, SCR, fetch, prepare
from measure import FMT, limits, measure


def table(name):
    return pd.read_csv(ROOT/f'{name}.csv', dtype={'cc_flags':str})


def acquire():
    SCR.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        (g, a), (w, b) = pool.map(lambda x: fetch(x, .8), (True, False))
    sample = prepare(g, w, outer=True)
    target = sample.iloc[0]
    assert target.source_id == table('peers').source_id.iloc[0]
    groups = []
    for flags in ('00', 'hh'):
        matches = sample[~sample.target & (sample.cc_flags.str[:2] == flags)]
        print(flags, len(matches))
        groups.append(matches.iloc[:100])
    pd.concat(groups).to_csv(ROOT/'outer.csv', index=False, float_format=FMT)
    pd.DataFrame([a,b]).to_csv(ROOT/'outer_sources.csv', index=False)


def test():
    peers, outer = table('peers'), table('outer')
    for key in ('source_id','designation'):
        assert outer[key].is_unique and set(peers[key]).isdisjoint(outer[key])
    assert (outer.offset >= .41*3600).all()
    assert (outer.bp_rp-peers.bp_rp.iloc[0]).abs().max() <= .05
    stats, trials = [], []
    for flags in ('00', 'hh'):
        group = outer[outer.cc_flags.str[:2] == flags]
        if len(group) < 20:
            print(flags, len(group), 'insufficient')
            continue
        result, controls = measure(pd.concat([peers.iloc[:1], group]), limits(), outer=True)
        stats.append(result.assign(flags=flags))
        trials.append(controls.assign(flags=flags))
    stats, trials = pd.concat(stats), pd.concat(trials)
    print(stats.to_string(index=False))
    print(trials.groupby(['flags','injection']).both.agg(['size','sum']))
    stats.to_csv(ROOT/'outer_budget.csv', index=False, float_format=FMT)
    trials.to_csv(ROOT/'outer_controls.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--fetch', action='store_true')
    if parser.parse_args().fetch:
        acquire()
    test()
