"""Replay a single planet in a separate output directory, optionally including injections."""
import argparse,time,sys,requests
import pandas as pd,numpy as np
from pathlib import Path
import test as pipeline
import fetch,inject
from stack import ROOT,SCR,label,data_for
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('planet')
    parser.add_argument('--inject',action='store_true')
    args=parser.parse_args()
    planet=args.planet
    table=pd.read_csv(ROOT/'orbits.csv')
    ix=np.flatnonzero(table.pl_name==planet)
    if len(ix)!=1:raise SystemExit('Choose one of '+', '.join(table.pl_name))
    p=table.iloc[ix[0]]
    out=SCR/'replay'/label(planet)
    out.mkdir(exist_ok=True,parents=True)
    pipeline.RESULT=out
    session=requests.Session()
    for split in ('early','late'):
        q=data_for(p,split)
        for r in q.itertuples():
            if not fetch.path(r).exists():
                fetch.get(session,r)
                time.sleep(5)
        pipeline.test(p,split)
        f=pipeline.fn(p,split)
        ref=ROOT/'results'/f.name
        if ref.exists():
            expected=pd.read_csv(ref)
            actual=pd.read_csv(f)
            assert np.array_equal(expected.idx.values,actual.idx.values)
            assert np.allclose(expected.score,actual.score,atol=2.e-4,equal_nan=True)
            print(split,'scores consistent with snapshot')
    if args.inject:
        t=inject.one(p,841370+int(ix[0]))
        t.to_csv(out/(label(planet)+'_injections.csv'),index=False)
        print(t.groupby('amplitude')[['selected','qualified']].sum())
if __name__=='__main__':main()
