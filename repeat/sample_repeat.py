"""Identify entirely different GJ 1214 nights before requesting their spectra."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
DOP=ROOT.parent/'doppler'
NAME='GJ 1214'
J=93032

def sample():
    q=pd.read_csv(DOP/'visits.csv')
    old=pd.read_csv(DOP/'selection.csv')
    old=old[old.hostname==NAME]
    x=q[q.hostname==NAME].copy()
    x['night']=np.floor(x.t_min-.5).astype(int)
    x=x[~x.night.isin(old.night)]
    assert len(old)==66 and len(x)==93 and x.night.nunique()==90
    x=x[(x.snr>=2)&(x.em_res_power>=100000)&(x.t_exptime>=25)&(x.em_min<4.9e-7)&(x.em_max>6.86e-7)]
    x=x.sort_values(['snr','t_min','dp_id'],ascending=[False,True,True]).drop_duplicates('night')
    x=x.sort_values('t_min').reset_index(drop=True)
    assert not x.dp_id.isin(old.dp_id).any() and not x.night.isin(old.night).any()
    return x

if __name__=='__main__':
    x=sample()
    print(len(x),x.snr.describe().round(2).to_dict())
    x.to_csv(ROOT/'nights.csv',index=False,lineterminator='\n')
