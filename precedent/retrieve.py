"""Reuse the Kepler long-cadence cache, recording the complete manifest."""
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'relay'))
import fetch,quarters
from fetch import pd
fetch.IDS=quarters.QuarterCodes(fetch.IDS)

def targets():
    prior=pd.read_csv(ROOT.parent/'facets/predictions.csv')
    kois=pd.read_csv(ROOT.parent/'transits/koi.csv.gz',comment='#')
    selected=prior[prior.planet.str.startswith('Kepler-')].merge(kois,left_on='planet',right_on='kepler_name')
    assert set(selected.kepid)=={4349452,12401863,9886361,9006186,11547513} and len(selected)==5
    return selected

if __name__=='__main__':
    rows=[]
    for kic in targets().kepid:
        fetch.folder(kic).mkdir(exist_ok=True,parents=True)
        for start in [0,9]:
            for q,url,n in fetch.filelist(kic,start):rows.append(fetch.fetch(kic,q,url,n))
    pd.DataFrame(rows).to_csv(ROOT/'manifest.csv',index=False)
    print(len(rows),sum(r['rows'] for r in rows))
