"""Identify same-scan neighbours and survey-wide repetitions in the telescope frame."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
BASE=ROOT.parent/'network'
F=1689100213.
COARSE=2929687.5
EARLY=2909

def main():
    blocks=pd.read_csv(BASE/'blocks.csv')
    scans=pd.read_csv(BASE/'scans.csv')
    out=[]
    same=[]
    for b in blocks.itertuples():
        with np.load(BASE/'reduced'/b.block) as data:
            start=int(data['start'])
            f=data['freq'].astype(float)
            n=np.rint((f-F)/COARSE).astype(int)
            delta=f-F-n*COARSE
            row=start+np.arange(len(f))
            scan=np.searchsorted(scans.stop.to_numpy(),row,side='right')
            ok=((scan==EARLY)&(abs(delta)<500))|((abs(n)<=3)&(abs(delta)<5000))
            out.append(pd.DataFrame(dict(row=row[ok],scan=scan[ok],freq=f[ok],order=n[ok],offset=delta[ok],
                        snr=data['snr'][ok],drift=data['drift'][ok])))
    tab=pd.concat(out,ignore_index=True).join(scans[['mjd','name','status','run','ra_deg','dec_deg']],on='scan')
    tab.to_csv(ROOT/'neighbours.csv',index=False,float_format='%.12g')
    print(tab.groupby('order').agg(n=('row','size'),fields=('name','nunique'),strong=('snr','max')).to_string())
    print(tab[tab.scan==EARLY][['freq','order','offset','snr','drift']].to_string(index=False))
    print(tab[tab.order==1].sort_values('offset',key=abs).head(8)[['mjd','name','offset','snr','drift']].round(5).to_string(index=False))

if __name__=='__main__':main()
