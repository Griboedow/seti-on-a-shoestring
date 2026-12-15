"""Additional PSF checks for four unflagged exposures without a DR24 match."""
from distribution import setup,frames,geometry,ROOT,save,hashlib,pd,np,SCR
from concurrent.futures import ThreadPoolExecutor
import secondary
import time,sys
STORE=SCR/'additional'

def measure(q,i,tic):
    r=q.loc[i]
    star=tic.loc[int(r.TIC)]
    assert np.isfinite(star.pmRA+star.pmDEC)
    for k in range(3):
        try:
            x=secondary.remeasure(r,star)
            break
        except Exception as e:
            print(i,type(e).__name__,str(e)[:100],flush=True)
            if k==2 or '403' in str(e) or '429' in str(e): raise
            time.sleep(20*(k+1))
    print(i,x,flush=True)
    dates=pd.read_csv(STORE/f'chosen{i}.csv').assign(node=i)
    dates['sha256']=[hashlib.sha256((STORE/f'comparison{a.expid}-{a.ccdid}-{a.qid}.fits').read_bytes()).hexdigest()
                     for a in dates.itertuples()]
    return dict(node=i,pmra=star.pmRA,pmdec=star.pmDEC,**x),dates

def run():
    q=setup().loc[[77,49,251,175]]
    geometry.CACHE=secondary.STORE=STORE
    STORE.mkdir(exist_ok=True)
    tic=geometry.catalog(sorted(q.TIC.unique()))
    with ThreadPoolExecutor(max_workers=1 if '--serial' in sys.argv else 2) as pool:
        data=list(pool.map(lambda i:measure(q,i,tic),q.index))
    save(pd.DataFrame([a for a,_ in data]),'unmatched.csv')
    save(pd.concat([b for _,b in data]),'unmatched_nights.csv')

if __name__=='__main__': run()
