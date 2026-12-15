"""Choose paths by geometry alone. Compare two independent bracket spacings."""
import json,hashlib
from intersect import ROOT,SCR,np,pd

def order(tic):
    return hashlib.sha256(f'crossing:{tic}'.encode()).hexdigest()

def select(step):
    data=pd.read_csv(SCR/f'cross_{step}.csv')
    return data.drop_duplicates('tic').head(1024).copy()

def save(table,name):
    table.to_csv(ROOT/name,index=False,lineterminator='\n',float_format='%.15g')

def run():
    report={s:json.loads((SCR/f'counts_{s}.json').read_text()) for s in ['0.75','0.375']}
    a,b=select('0.75'),select('0.375')
    m=a[['tic','tdb1','tdb2']].merge(b,on='tic',suffixes=('_coarse',''))
    delta=np.maximum(abs(m.tdb1-m.tdb1_coarse),abs(m.tdb2-m.tdb2_coarse))*86400
    assert len(b)==1024 and b.tic.is_unique and b.divergence_min.is_monotonic_increasing
    report.update(chosen=len(b),same_stars=len(m),same_to_one_second=int((delta<1).sum()),
                  worst_divergence_min=float(b.divergence_min.max()),
                  median_abs_offset_hours=float(b.lag_hours.abs().median()))
    print(report)
    save(b,'targets.csv')
    save(b[['tic']].sort_values('tic',key=lambda x:x.map(order)).head(256),'controls.csv')
    (ROOT/'counts.json').write_text(json.dumps(report,indent=2)+'\n',newline='\n')
if __name__=='__main__':run()
