"""Measure field-wide losses on the preselected flagged exposures."""
import pandas as pd
import numpy as np
from prepare import ROOT,SCR,distances


def neighbors(r):
    data = pd.read_csv(SCR/f'field_{r.tic}.csv')
    raw = pd.read_csv(SCR/f'{r.tic}.csv')
    hit = raw[(raw.expid==r.expid)&(raw.catflags==32768)].iloc[0]
    # Compare stars in the same detector quadrant. The 361-day field
    # cutouts use >=10 baseline visits because they span a shorter time.
    d = data[(data.ccdid==hit.ccdid)&(data.qid==hit.qid)&
             (data.filtercode=='z'+r.band)&data.mag.between(13,21)&
             (data.magerr>0)&(data.magerr<=.1)].copy()
    d['raw'] = 10.**(-.4*(d.mag-16.))
    base = d[d.catflags==0].groupby('oid').raw.agg(['median','size'])
    on = d[d.expid==r.expid].copy()
    on['sep'] = distances(on,r.ra,r.dec)
    on = on[on.sep.between(10,90)].drop_duplicates('oid').join(base,on='oid')
    on = on[on['size']>=10].copy()
    on['relative'] = on.raw/on['median']
    on['tic'] = r.tic
    return on[['tic','expid','oid','sep','catflags','size','relative']]


def main():
    summary,rows=[],[]
    for r in pd.read_csv(ROOT/'field_selection.csv').itertuples():
        controls = neighbors(r)
        rows.append(controls)
        out = dict(tic=r.tic,expid=r.expid,band=r.band,target=r.flux,n=len(controls))
        if len(controls)>=3:
            median = controls.relative.median()
            out.update(field=median,mad=np.median(abs(controls.relative-median)),
                       corrected=r.flux/median,dip=r.flux/median<=.9)
        summary.append(out)
    table = pd.DataFrame(summary)
    print(table.round(4).to_string(index=False))
    table.to_csv(ROOT/'fields.csv',index=False,float_format='%.10g')
    pd.concat(rows,ignore_index=True).to_csv(ROOT/'neighbors.csv',index=False,float_format='%.10g')


if __name__=='__main__':
    main()
