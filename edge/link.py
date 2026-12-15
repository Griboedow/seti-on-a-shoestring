"""Evaluate the frozen independent K-band ranking on all eligible D6 stars."""
import sys
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'chemistry'))
import score

def run():
    d=pd.read_csv(ROOT/'comparison.csv',dtype={'id':str})
    assert d.id.is_unique and len(d)==85
    complete,results=score.compare(d[d.eligible])
    complete.to_csv(ROOT/'chemistry.csv',index=False)
    pd.DataFrame([results]).to_csv(ROOT/'association.csv',index=False)
    print(results)
    print(complete.nsmallest(3,'shape_rank')[['id','shape_rank','CO','contrast']])

if __name__=='__main__':run()
