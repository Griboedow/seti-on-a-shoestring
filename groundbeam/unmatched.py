"""Additional PSF checks for four unflagged exposures without a DR24 match."""
from distribution import setup,frames,geometry,ROOT,save,hashlib,pd,np,SCR
from concurrent.futures import ThreadPoolExecutor
import secondary
import time,sys,requests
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

def motion(tic):
    # The TIC row for 160423353 has no proper motion.
    path=STORE/'gaia49.csv'
    sql=("SELECT source_id,ra,dec,ref_epoch,pmra,pmdec,parallax,phot_g_mean_mag,ruwe "
         "FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
         "CIRCLE('ICRS',235.7614,76.6049,0.005)) ORDER BY source_id")
    if not path.exists():
        r=requests.post("https://gea.esac.esa.int/tap-server/tap/sync",
            data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),timeout=(16,100))
        r.raise_for_status()
        assert r.text.startswith('source_id,')
        path.write_bytes(r.content)
    a=pd.read_csv(path)
    near=np.hypot((a.ra-235.7614)*np.cos(np.deg2rad(76.6049)),a.dec-76.6049)*3600<1.
    assert near.sum()==1 and int(a.loc[near,'source_id'].item())==1707080248386072832
    tic.loc[160423353,['pmRA','pmDEC']]=a.loc[near,['pmra','pmdec']].to_numpy()[0]
    save(a,'position49.csv')

def run():
    q=setup().loc[[77,49,251,175]]
    geometry.CACHE=secondary.STORE=STORE
    STORE.mkdir(exist_ok=True)
    tic=geometry.catalog(sorted(q.TIC.unique()))
    motion(tic)
    if "--single" in sys.argv:
        measure(q,49,tic)
        return
    with ThreadPoolExecutor(max_workers=1 if '--serial' in sys.argv else 2) as pool:
        data=list(pool.map(lambda i:measure(q,i,tic),q.index))
    save(pd.DataFrame([a for a,_ in data]),'unmatched.csv')
    save(pd.concat([b for _,b in data]),'unmatched_nights.csv')

if __name__=='__main__': run()
