"""Predict a full receiver-frame comb from a single post-selected line."""
from search import ROOT,load
import numpy as np,pandas as pd
def main():
    m,a=load()
    t=pd.read_csv(ROOT/'primary_triplets.csv').query('min_gap>600')
    assert len(t)==1
    r=t.iloc[0]
    idx=[r.scan1_1,r.scan2_1,r.scan2_2]
    lows=np.array([r.hz_a_1,r.hz_c_1,r.hz_c_2])
    highs=np.array([r.hz_b_1,r.hz_d_1,r.hz_d_2])
    ticks=lows/1372
    print('Tick Hz',ticks,'held-out high harmonics in Hz',highs-1725*ticks)
    first=m.iloc[idx[0]]
    times=(m.mjd-first.mjd)*86400.
    curve=np.polyfit(times.iloc[idx],ticks,2)
    rows=[]
    for i in m.index[times.abs()<4500]:
        obs=m.iloc[i]
        pred=np.polyval(curve,times[i])
        f,d,s=a[:,obs.start:obs.stop]
        q=np.rint(f/pred)
        mask=(q>=1100)&(q<=1900)&(abs(f-pred*q)<=10.)
        for k in np.flatnonzero(mask):
            rows.append(dict(scan=i,name=obs['name'],elapsed_s=int(round(times[i])),harmonic=int(q[k]),frequency=f[k],drift=d[k],snr=s[k],error_hz=f[k]-q[k]*pred))
    df=pd.DataFrame(rows).sort_values(['elapsed_s','harmonic'])
    df.to_csv(ROOT/'comb.csv',index=False)
    print(df.groupby(['scan','name']).harmonic.nunique().to_string())
    # Search all remaining pointings for the 1372/1725 signature, allowing
    # a different common fractional offset. Exclude the three input scans.
    rows=[]
    from filter import nearest
    for i,obs in enumerate(m.itertuples()):
        if i in idx:continue
        f,d,s=a[:,obs.start:obs.stop]
        ab=np.flatnonzero((abs(f-1372.e6)<8e4)&(d!=0))
        for k in ab:
            hz=f[k]/1372
            q=np.rint(f/hz)
            err=f-q*hz
            mask=(q>=1100)&(q<=1900)&(abs(err)<=10.)
            if (mask&(q==1725)).any() or np.unique(q[mask]).size>=5:
                rows.append(dict(scan=i,name=obs.name,on=obs.on,epoch=obs.mjd,tick=hz,
                  n=np.unique(q[mask]).size,high=bool((mask&(q==1725)).any()),
                  harmonics=' '.join(map(str,np.unique(q[mask]).astype(int)))))
    df=pd.DataFrame(rows)
    df.to_csv(ROOT/'comb_other.csv',index=False)
    if len(df):
        print(len(df),df.scan.nunique(),'pointings, independent higher line',df.high.sum())
        print(df.nlargest(5,'n').iloc[:,:-1].to_string(index=False))
if __name__=='__main__':main()
