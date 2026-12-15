"""Plot the exact null and injection recovery from the compact tables."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from audit import ROOT, conditional

def figure():
    d=pd.read_csv(ROOT/'pairs.csv')
    check=pd.read_csv(ROOT/'checks.csv').iloc[0]
    power=pd.read_csv(ROOT/'power.csv')
    law=conditional([g for _,g in d.groupby('block')])
    n=np.arange(len(law))
    obs=int(check.past_hits)
    c='#143343'
    teal='#057d80'
    orange='#c74e28'
    pale='#b2c9d0'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.edgecolor':'#abc1c6',
            'axes.labelcolor':c,'xtick.color':c,'ytick.color':c,'text.color':c,'axes.titlecolor':c})
    fig,ax=plt.subplots(1,2,figsize=(10.5,4.2),gridspec_kw={'width_ratios':[1.18,1]})
    fig.subplots_adjust(left=.077,right=.962,bottom=.22,top=.75,wspace=.31)
    fig.text(.024,.92,'Pairs with two unusually red stars',size=16,weight='bold')
    fig.text(.024,.835,f'Past passages   {obs} / {int(check.past_n):,}          Future passages   {int(check.future_hits)} / {int(check.future_n):,}          Conditional upper-tail p = {check.p_upper:.3g}',size=10.6)
    a=ax[0]
    a.bar(n,law,color=np.where(n==obs,orange,np.where(n>obs,teal,pale)),width=.86)
    support=np.flatnonzero(law>law.max()*.003)
    a.set_xlim(min(obs,support[0])-1.2,max(obs,support[-1])+1.2)
    a.set_ylim(0,law.max()*1.34)
    a.annotate(f'Observed {obs}',(obs,law[obs]),(obs,law.max()*1.17),ha='center',color=orange,
               arrowprops={'arrowstyle':'->','color':orange,'lw':1.2},weight='bold')
    a.set_xlabel('Double red tails after a passage')
    a.set_ylabel('Probability under the null')
    a.set_title('If time direction makes no difference',loc='left',size=10.5,weight='bold')
    a=ax[1]
    y=np.arange(len(power))
    counts=power.n90.to_numpy()
    a.barh(y,counts,color=teal,height=.52)
    for k,j in enumerate(counts):a.text(j+counts.max()*.026,k,str(j),va='center',weight='bold')
    a.set_yticks(y,[f'{m:.2f} mag' for m in power.w3_mag])
    a.set_xlim(0,1.22*counts.max())
    a.set_ylim(len(y)-.45,-.55)
    a.set_title('Pairs needed for 90% detection power',loc='left',size=10.5,weight='bold')
    a.set_xlabel('Injected post-passage pairs')
    for axis in ax:
        axis.spines[['top','right']].set_visible(False)
        axis.tick_params(length=3,pad=4)
    fig.text(.024,.04,'A red tail is the upper 5% of matched W2−W3 colours. Injections brighten both stars in W3 only, after catalogue selection.',size=9)
    fig.savefig(ROOT/'encounters.png',dpi=180,facecolor='white')
    plt.close(fig)

if __name__=='__main__':figure()
