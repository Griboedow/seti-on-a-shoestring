"""Use the existing optical and Ks sample, discarding catalogue WISE means."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys
import hashlib
import json

ROOT = Path(__file__).resolve().parent
SCR = ROOT / 'scratch'
SCR.mkdir(exist_ok=True)

def save(d, name):
    comp = dict(method='gzip', mtime=0) if str(name).endswith('.gz') else None
    d.to_csv(ROOT / name, index=False, float_format='%.14g', lineterminator='\n', compression=comp)

def run():
    sys.path.insert(0, str(ROOT.parent / 'shortwave/hosts'))
    from select_stars import stars
    _, d, _ = stars()
    exclude = pd.read_csv(ROOT.parent / 'magnetic/sample.csv', dtype={'source_id':'Int64'})
    cols = ['id','RA_ICRS','DE_ICRS','pmRA','pmDE','Plx','Ksmag']
    x = d.loc[~d.id.isin(exclude.source_id), cols].copy().sort_values('id')
    x = x.rename(columns={'id':'source_id'})
    assert len(d) == 14482 and x.source_id.is_unique
    print(len(d),len(x))
    save(x,'targets.csv.gz')

if __name__ == '__main__':
    run()
