"""Check each W3 outlier and its companion on individual WISE exposures."""
from concurrent.futures import ThreadPoolExecutor
import io
import re
import numpy as np
import pandas as pd
from astropy.table import Table
from fetch import ROOT
from followup import cached

COLUMNS=('ra,dec,mjd,scan_id,frame_num,w2mpro,w2sigmpro,w3mpro,w3sigmpro,w3snr,'
         'w3rchi2,cc_flags,ph_qual,sso_flg,qual_frame,qi_fact,saa_sep,dtanneal,'
         'moon_masked,w3flux,w3sigflux,w3mag,w3sigm')

def frame_table(r,band):
    p=cached(f'{r.id}_{band}band.tbl','https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',
             dict(catalog=f'allsky_{band}band_p1bs_psd',spatial='cone',
                  objstr=f'{r.ra10:.7f} {r.dec10:+.7f}',radius=2.5,radunits='arcsec',outfmt=1,
                  selcols=COLUMNS))
    txt=p.read_text()
    n=int(re.search(r'RowsRetrieved\s*=\s*(\d+)',txt).group(1))
    if n==0:
        return pd.DataFrame()
    data=Table.read(io.BytesIO(p.read_bytes()),format='ascii.ipac').to_pandas()
    assert len(data)==n
    data['id']=r.id
    data['bands']=band
    data['expected_W3']=r.W3+r.excess
    data['delta']=data.expected_W3-data.w3mpro
    # Keep upper limits in the input table. Report attrition before interpreting
    # a median of detections, which could be biased at low S/N.
    data['usable']=((data.qual_frame>0)&(data.sso_flg==0)&
                    (data.cc_flags.str[2]=='0')&(data.moon_masked.str[2]=='0'))
    data['detected']=data.w3sigmpro.notna()
    return data

def spitzer(r):
    p=cached(f'{r.id}_spitzer.xml','https://irsa.ipac.caltech.edu/SIA',
             dict(COLLECTION='spitzer_sha',POS=f'CIRCLE {r.ra10:.7f} {r.dec10:.7f} 0.003',
                  CLOSEST='FACILITY,INSTRUMENT'))
    t=Table.read(io.BytesIO(p.read_bytes()),format='votable')
    return dict(id=r.id,n_rows=len(t),
                instruments=','.join(sorted(set(map(str,t['instrument_name'])))) if len(t) else '')

def run():
    q=pd.read_csv(ROOT/'pair_scores.csv')
    d=pd.read_csv(ROOT/'targets.csv')
    cases=q.loc[q.in_primary & (q.excess_1|q.excess_2)]
    d=d[d.pair.isin(cases.SourceID1)]
    with ThreadPoolExecutor(2) as ex:
        frames=[ex.submit(frame_table,r,band) for r in d.itertuples() for band in [4,3]]
        sky=[ex.submit(spitzer,r) for r in d.loc[d.excess>=.2].itertuples()]
        f=pd.concat([task.result() for task in frames]).sort_values(['id','mjd'])
        f.to_csv(ROOT/'exposures.csv',index=False,float_format='%.10g')
        summary=[]
        for (star,band),g in f.groupby(['id','bands']):
            h=g.loc[g.usable & g.detected]
            i=len(h)//2
            summary.append(dict(id=star,bands=band,total=len(g),usable=int(g.usable.sum()),
                detections=len(h),days=h.mjd.max()-h.mjd.min(),lowest_snr=h.w3snr.min(),
                median_delta=h.delta.median(),first_delta=h.delta.iloc[:i].median(),
                last_delta=h.delta.iloc[i:].median(),above_baseline=int((h.delta>0).sum())))
        results=pd.DataFrame(summary)
        results.to_csv(ROOT/'exposure_summary.csv',index=False,float_format='%.7g')
        print(results.round(3).to_string(index=False),flush=True)
        avail=pd.DataFrame([task.result() for task in sky])
        avail.to_csv(ROOT/'spitzer_coverage.csv',index=False)
        print(avail.to_string(index=False))

if __name__=='__main__':
    run()
