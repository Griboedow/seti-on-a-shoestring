"""Diagnostics of post hoc filters. No claims of independent replication."""
from shared import ROOT, trial, peak, WIDTHS, C
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def main():
    d=pd.read_csv(ROOT/'selected.csv')
    m=pd.read_csv(ROOT/'scans.csv')
    stats=pd.read_csv(ROOT/'results.csv')
    s=m[m.reliable & (m.off_count>=2)].drop_duplicates('name')
    # The 2017 paper describes suppression from 1.2 to 1.35 GHz.
    # The linked table nevertheless has some rows in this range.
    ok=~d.freq.between(1200000000,1350000000)
    out=[];counts=[];alternative=[]
    for j,key in enumerate(['matched','quiet']):
        e=d[d[key]]
        counts.append(dict(sample=key,in_suppression_band=int((~ok[e.index]).sum()),total=len(e),stars=e.name.nunique()))
        outside=d[d[key]&ok].copy()
        out.extend(trial(outside,s,'no_notch_'+key,4999,8843+j))
        for mode,df in [('all',e),('passband',outside)]:
            v=df.sort_values(['name','helio_hz'])
            ids=pd.factorize(v.name)[0]
            vals=v.helio_hz.values
            for scale in [-1,0,1]:
                a=vals*(1+scale*v.RV.values/C)
                for w in WIDTHS:
                    p,x=peak(a,ids,w)
                    alternative.append(dict(sample=key,band=mode,velocity_sign=scale,width=w,stars=p,left_hz=x))
    pd.DataFrame(counts).to_csv(ROOT/'notch_counts.csv',index=False)
    pd.DataFrame(alternative).to_csv(ROOT/'wrong_sign.csv',index=False)
    pd.DataFrame(out).to_csv(ROOT/'no_notch_results.csv',index=False)
    fig,ax=plt.subplots(1,2,figsize=(10,4.35),layout='constrained')
    for j,(key,label) in enumerate([('matched','Receiver drift matched'),('quiet','Sparse control frequencies')]):
        a=ax[j]
        z=pd.read_csv(ROOT/f'{key}_trials.csv')['10000']
        ctl=z.iloc[1:].value_counts().sort_index()
        a.bar(ctl.index,100*ctl.values/(len(z)-1),color='#90b7c8',width=.82)
        a.axvline(z.iloc[0],color='#b74016',lw=2.2,label=f'Observed maximum = {z.iloc[0]}')
        a.set(title=label,xlabel='Maximum distinct stars in 10 kHz')
        a.spines[['top','right']].set_visible(False)
        a.legend(frameon=False,loc='upper right',fontsize=9)
        a.set_ylim(0,1.3*a.get_ylim()[1])
    ax[0].set_ylabel('Shuffled velocity trials (%)')
    fig.suptitle('Shared radio frequencies also appear with scrambled stellar velocities',fontweight='bold',fontsize=13)
    fig.savefig(ROOT/'shared.png',dpi=150)
if __name__=='__main__': main()

