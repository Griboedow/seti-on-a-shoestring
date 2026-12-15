"""Check the two endpoint scores under each quarter omission and input channel."""
import sys
import pairs as p
from pairs import ROOT,np,pd,kepler
sys.path.insert(0,str(ROOT.parent/'bias'))
from filters import line

def centered(q):
    y=q.fields['PDCSAP_FLUX']
    d=np.where(q.good,y-line(y,q.good),np.nan)
    if np.isfinite(d).sum()<16:return d*np.nan
    s=1.4826*np.nanmedian(abs(d-np.nanmedian(d)))
    d=np.clip(d/s,-5.,5.)
    f=np.full_like(d,np.nan)
    f[1:-1]=d[:-2]+d[1:-1]+d[2:]
    if np.isfinite(f).sum()<16:return f*np.nan
    f-=np.nanmedian(f)
    return np.clip(f/(1.4826*np.nanmedian(abs(f))),-5.,5.)

def main():
    results=[]
    for r in pd.read_csv(ROOT/'checked.csv').query("channel=='PDCSAP_FLUX'").itertuples():
        data=kepler.load(r.kic,'late')
        for field in ['PDCSAP_FLUX','SAP_FLUX','LINE','SAP_BKG','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2']:
            frames=[(q,centered(q) if field=='LINE' else p.measure(q,field)[0]) for q in data]
            omitted=[0]+([q.number for q,z in frames] if field in ['PDCSAP_FLUX','SAP_FLUX','LINE'] else [])
            for k in omitted:
                row,_,_=p.evaluate(r,[(q,z) for q,z in frames if q.number!=k])
                if field=='PDCSAP_FLUX' and not k:
                    assert r.trips==row['trips'] and np.isclose(r.rank,row['rank'],equal_nan=True)
                results.append(dict(field=field,omitted=k,**row))
    out=pd.DataFrame(results)
    out.to_csv(ROOT/'quarters.csv',index=False,float_format='%.10g')
    print(out.query("kic==11361646 and (omitted==0 or field=='PDCSAP_FLUX' or omitted==14)")[['field','omitted','trips','launch_rank','arrival_rank','rank']].round(5).to_string(index=False))

if __name__=='__main__':main()
