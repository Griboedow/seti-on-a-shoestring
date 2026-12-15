"""Verify the frozen sample, source identifiers and optional original cache."""
import argparse
import hashlib
import json
from pathlib import Path
import pandas as pd
from fetch import DATA,ROOT

def snapshot():
    return {p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(DATA.iterdir()) if p.is_file()}

def run():
    parser=argparse.ArgumentParser()
    parser.add_argument('--snapshot',action='store_true',help='Check the byte-identical archived downloads')
    args=parser.parse_args()
    if args.snapshot:
        manifest=ROOT/'data.sha256'
        expected={row[66:]:row[:64] for row in manifest.read_text().splitlines()}
        assert snapshot()==expected, 'Downloads differ from the original capture. Archive headers can change.'
        print('Original cache verified',len(expected))
    q=pd.read_csv(ROOT/'pair_scores.csv')
    p=q[q.in_primary]
    d=pd.read_csv(ROOT/'targets.csv')
    f=pd.read_csv(ROOT/'exposure_summary.csv')
    b=pd.read_csv(ROOT/'blend_summary.csv').query('radius==5.5')
    c=json.loads((ROOT/'counts.json').read_text())
    assert len(p)==c['primary']['pairs']==390
    assert len(q)==1066 and q.joint.sum()==1 and p.joint.sum()==0
    assert p.twin.sum()==106 and p.grey_excess.sum()==0
    assert p.excess_1.sum()==0 and p.excess_2.sum()==3
    assert len(d)==16 and d.id.is_unique and d.id.dtype.kind=='i'
    assert pd.concat([p.SourceID1,p.SourceID2]).is_unique
    assert set(d.id).issubset(set(pd.read_csv(ROOT/'gaia.csv').Source))
    assert len(pd.read_csv(ROOT/'sky_controls.csv'))==702
    for sid,n in [(6447718467987494784,18),(6790307118467895040,10)]:
        t=f[(f.id==sid)&(f.bands==4)].iloc[0]
        assert t.usable==t.detections==t.above_baseline==n
        assert b[b.id==sid].shape[0]==1
    assert (ROOT/'wide_pairs.png').stat().st_size>50000
    print('Sample, controls, follow-up, and figure verified')

if __name__=='__main__':
    run()
