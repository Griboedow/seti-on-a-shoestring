"""Post-selection diagnostics. No p-value is assigned to this track."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from search import ROOT,C
def main():
    s=pd.read_csv(ROOT/'scans.csv').set_index('scan')
    n=np.load(ROOT/'hits11.npz')
    ix=(n['beam']==0)&(n['tstart'].astype(int)==61006)
    d=pd.DataFrame({k:n[k][ix] for k in ['beam','frequency','driftRate','snr','tstart']})
    d['row']=np.nonzero(ix)[0]
    sub=s.loc[17:32]
    d['scan']=np.argmin(abs(d.tstart.to_numpy()[:,None]-sub.mjd.to_numpy()),axis=1)+17
    d['hz']=d.frequency*1e6
    d=d.join(s[['mjd','v_kms','a_kms2','utc']],on='scan')
    d['v']=d.v_kms+(d.tstart-d.mjd)*86400*d.a_kms2
    d['rest']=d.hz/(1-d.v/C)
    # A wider window than the six initial detections. No nearest-neighbour
    # pruning, so a nearby but different interfering line may also be included.
    g=d[d.hz.between(983974000,983978000)].sort_values('scan').copy()
    print('984 MHz window:',len(g))
    ref=g[g.scan.between(19,24)].rest.median()
    g['predicted_hz']=ref*(1-g.v/C)
    g['difference_hz']=g.hz-g.predicted_hz
    g['expected_drift']=-ref*g.a_kms2/C
    g['implied_base_hz']=g.hz/41
    g.to_csv(ROOT/'track_984.csv',index=False)
    print(g[['scan','row','snr','difference_hz','expected_drift','driftRate']].round(4).to_string(index=False))
    h=[]
    for r in g.itertuples():
        a=d[d.scan==r.scan]
        for harmonic in range(36,72):
            if harmonic==41: continue
            pred=harmonic*r.implied_base_hz
            e=a.hz-pred
            for j in a.index[abs(e)<=4]:
                h.append(dict(scan=r.scan,primary_row=r.row,other_row=a.row[j],harmonic=harmonic,actual_hz=a.hz[j],predicted_hz=pred,offset_hz=e[j],observed_slope=a.driftRate[j],predicted_slope=r.driftRate*harmonic/41))
    h=pd.DataFrame(h)
    h.to_csv(ROOT/'harmonics.csv',index=False)
    print('harmonics',h.to_string(index=False))
    # Other sessions. For each distinct frequency count independent beam labels
    # rather than treating every duplicate at an identical grid point as evidence.
    other=[]
    for m in ['11','12']:
        with np.load(ROOT/f'hits{m}.npz') as nn:
            freq=nn['frequency']
            mask=(freq>983.974)&(freq<983.978)&(nn['tstart'].astype(int)!=61006)&(nn['numTimesteps']>21)
            u=pd.DataFrame({k:nn[k][mask] for k in ['frequency','tstart','beam','driftRate','snr']})
            u['scan']=np.argmin(abs(u.tstart.to_numpy()[:,None]-s.mjd.to_numpy()),axis=1)
            u['scan']=s.index.to_numpy()[u.scan]
            other.append(u)
    others=pd.concat(other).groupby(['scan','frequency','driftRate']).agg(beams=('beam','nunique'),strongest_snr=('snr','max')).reset_index()
    others=others.join(s.utc,on='scan')
    others.to_csv(ROOT/'other_pointings.csv',index=False)
    print('max other beams',others.groupby('scan').beams.max().to_dict())
    # Diagnostic using only the 27 Nov session, with inline labels.
    x=24*(g.tstart-61006)
    fig,ax=plt.subplots(2,1,figsize=(10,6.6),sharex=True,height_ratios=[1,1.35],layout='constrained')
    for a in ax:
        a.spines[['right','top']].set_visible(False)
        a.grid(True,color='#dfe6ea',linewidth=.75)
        a.axvspan(x.iloc[2]-.07,x.iloc[7]+.07,color='#d6eee7',alpha=.8)
        a.ticklabel_format(useOffset=False)
    ax[0].plot(x,g.difference_hz,'o',color='#173856')
    ax[0].axhline(0,color='#118574',linewidth=1.5)
    ax[0].set_ylabel('Residual (Hz)')
    ax[0].set_title('The 984 MHz detections follow the predicted drift only briefly',loc='left',fontweight='bold',fontsize=13,pad=14)
    ax[0].text(3.47,.84,'Six scans',ha='center',transform=ax[0].get_xaxis_transform(),color='#135749')
    ax[1].plot(24*(sub.mjd-61006),-ref*sub.a_kms2/C,'-',lw=2.3,color='#118574',label='Predicted for 3I/ATLAS')
    ax[1].plot(x,g.driftRate,'o',color='#173856',label='Detections from 983.974 to 983.978 MHz')
    ax[1].axhline(0,color='#85909c',linewidth=.8)
    ax[1].set_ylabel('Frequency drift (Hz/s)')
    ax[1].set_xlabel('Hours UTC on 27 November 2025')
    ax[1].legend(loc='upper left',frameon=False)
    fig.text(.01,-.05,'Each point is a separate detection. Their common origin is unproven.',color='#364654',fontsize=9)
    fig.savefig(ROOT/'track.png',dpi=155,bbox_inches='tight')
if __name__=='__main__': main()

