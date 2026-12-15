"""Direct PSF checks of the three incomplete measurements among the five highest predictions."""
from distribution import setup,frames,geometry,ROOT,save,hashlib,pd,np,SCR
import secondary
STORE=SCR/"nights"

def run():
    q=setup().loc[[16,31,37]]
    geometry.CACHE=secondary.STORE=STORE
    STORE.mkdir(exist_ok=True)
    tic=geometry.catalog(sorted(q.TIC.unique()))
    rows=[]
    dates=[]
    for i,r in q.iterrows():
        star=tic.loc[int(r.TIC)]
        assert np.isfinite(star.pmRA+star.pmDEC)
        x=secondary.remeasure(r,star)
        rows.append(dict(node=i,pmra=star.pmRA,pmdec=star.pmDEC,**x))
        nights=pd.read_csv(STORE/f'chosen{i}.csv').assign(node=i)
        dates.append(nights)
        print(i,x,flush=True)
    save(pd.DataFrame(rows),'nights.csv')
    d=pd.concat(dates)
    d['sha256']=[hashlib.sha256((STORE/f'comparison{r.expid}-{r.ccdid}-{r.qid}.fits').read_bytes()).hexdigest()
                 for r in d.itertuples()]
    save(d,'comparison_nights.csv')

if __name__=='__main__': run()
