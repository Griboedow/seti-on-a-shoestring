"""Use only optical and astrometric columns to choose a new set of D6 standards."""
from pathlib import Path
import gzip
import sys
import os

for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[key] = '1'
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent
SCR = ROOT / 'scratch'
SCR.mkdir(exist_ok=True)
B = '6790307118467895040'
A = '6790307049748417792'
OPTICAL = ('GaiaEDR3 RA_ICRS DE_ICRS Plx e_Plx pmRA pmDE Gmag RFG BPmag RFBP RPmag RFRP '
           'RUWE IPDfmp GCNSprob WDprob').split()
IR = '2MASS Jmag e_Jmag Hmag e_Hmag Ksmag e_Ksmag W1mag e_W1mag W2mag e_W2mag W3mag e_W3mag'.split()
SCALES = dict(bp_rp=.04, g_rp=.015, MG=.15, Gmag=.25, abs_beta=35.)


def save(q, name):
    q.to_csv(ROOT / name, index=False, lineterminator='\n', float_format='%.12g')


def gcns(name, cols):
    p = REPO / 'twins' / 'data' / (name + '.tsv.gz')
    with gzip.open(p, 'rt', encoding='utf-8') as f:
        header = next(line for line in f if line.strip() and not line.startswith('#'))
        next(f)
        next(f)
        frame = pd.read_csv(f, names=header.rstrip().split('\t'), sep='\t', skipinitialspace=True,
                            comment='#', low_memory=False, usecols=cols)
    if name == 'stars':
        assert frame.GaiaEDR3.dtype.kind == 'i' and frame.GaiaEDR3.is_unique and len(frame) == 331312
        frame['id'] = frame.GaiaEDR3.astype(str)
    return frame


def standards():
    return pd.read_csv(ROOT / 'targets.csv', dtype={'id': str})


def old():
    return pd.read_csv(REPO / 'colour' / 'targets.csv', dtype={'id': str}).id.iloc[1:].tolist()


def excluded():
    names = old() + [B, A, '1005873614080407296']
    names.extend(pd.read_csv(REPO / 'edge' / 'targets.csv', dtype={'id': str}).id.tolist())
    return names


def field(ir=False):
    d = gcns('stars', OPTICAL + (IR if ir else []))
    pairs = gcns('systems', ['SourceID1', 'SourceID2'])
    coord = SkyCoord(d.RA_ICRS, d.DE_ICRS, unit='deg')
    d['b'] = coord.galactic.b.deg
    d['abs_beta'] = abs(coord.barycentrictrueecliptic.lat.deg)
    d['bp_rp'] = d.BPmag - d.RPmag
    d['g_rp'] = d.Gmag - d.RPmag
    d['MG'] = d.Gmag + 5. * np.log10(d.Plx.where(d.Plx > 0.)) - 10.
    d['pool'] = (~d.GaiaEDR3.isin(pd.concat([pairs.SourceID1, pairs.SourceID2])) &
                 ~d.id.isin(excluded()) & (d.GCNSprob > .9) & (d.WDprob < .1) &
                 (d.Plx >= 10.) & (d.Plx / d.e_Plx >= 20.) & (d.RUWE < 1.3) & (d.IPDfmp <= 1) &
                 (d.RFG > 100) & (d.RFBP > 25) & (d.RFRP > 25) & (abs(d.b) > 15.) &
                 (np.hypot(d.pmRA, d.pmDE) < 1000.) & d[list(SCALES)].notna().all(axis=1))
    d = d.set_index('id', drop=False)
    d['distance2'] = sum(((d[k] - d.loc[B, k]) / v)**2 for k, v in SCALES.items())
    return d


def run():
    d = field()
    pool = d[d.pool].reset_index(drop=True).sort_values(['distance2', 'id'])
    top = pool.iloc[:20]
    stars = pd.concat([d.loc[[B]], top], ignore_index=True).drop(columns=['GaiaEDR3', 'pool'])
    stars['ra25'] = (stars.RA_ICRS + 9.85 * stars.pmRA / (3.6e6 * np.cos(np.radians(stars.DE_ICRS)))) % 360.
    stars['dec25'] = stars.DE_ICRS + 9.85 * stars.pmDE / 3.6e6
    assert len(stars) == 21 and stars.id.is_unique and not set(top.id) & set(excluded())
    save(stars, 'targets.csv')
    print(len(pool), 'eligible optical standards')
    print(stars[['id', *SCALES, 'distance2']].round(5).to_string(index=False))


if __name__ == '__main__':
    run()
