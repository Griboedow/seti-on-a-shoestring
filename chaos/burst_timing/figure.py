"""Reproduce the two receivers' phase histograms from the checked trial-0 replays."""
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
from catalogue import HERE,load_groups
from receiver import sample,train
from replay import observed
from new_trials import simulate
from study import locked
from revision import checked,train_three,extra

def replay_sample(three,signal):
    groups=load_groups()
    base=965842 if three else 5680
    phase=np.random.default_rng(base).uniform(0,1 if three else .5)
    arm=('allowed' if three else 'bounded') if signal else 'one_slot'
    def generate(key,j):
        if three:
            return simulate(groups[key],arm,phase,base+j)
        return observed(groups[key],arm,24.,phase,base+j)[0]
    fit=(train_three if three else train)(generate('F1',1))[0]
    return generate('F2',2),fit

def main():
    fg='#162e42'
    muted='#405669'
    accent='#077d83'
    danger='#b34128'
    real='#38628d'
    plt.rcParams.update({'font.size':10,'text.color':fg,'axes.labelcolor':muted,
                         'xtick.color':muted,'ytick.color':muted,'axes.spines.top':False,
                         'axes.spines.left':False,'axes.spines.right':False,'axes.edgecolor':'#ccd6db'})
    fig,axes=plt.subplots(2,3,figsize=(12,6.45))
    fig.subplots_adjust(left=.075,right=.98,top=.75,bottom=.18,hspace=.72,wspace=.27)
    fig.text(.028,.935,'A single timing slot can look like two choices',fontsize=20,weight='bold')
    fig.text(.03,.885,'The lower receiver reserves a third slot. A timing rule with no payload fills that slot too.',
             color=muted,fontsize=12)
    inp=[(sample(load_groups()['F2']),locked()['20220912A']['models'][0]),
         (sample(extra()['L3']),checked()['models'][0])]
    headings=['Replay  /  one slot, no data','Replay  /  two chosen slots','Sky  /  held-out FAST events']
    for k,title in enumerate(headings):
        axes[0,k].text(0,1.36,title,fontsize=11.5,weight='bold',transform=axes[0,k].transAxes)
    edges=np.arange(-5.5,25.5)/30
    for j in range(2):
        for k in range(3):
            s,model=inp[j] if k==2 else replay_sample(j,k)
            ax=axes[j,k]
            r=(s.coordinates()*model['f']-model['phase']-edges[0])%1+edges[0]
            count,_=np.histogram(r,bins=edges)
            center=(edges[1:]+edges[:-1])/2
            color=real if k==2 else (accent if k==1 else danger)
            if j:
                ax.axvspan(edges[0],-1/6,color='#fce7dc',zorder=-2)
                ax.axvspan(.5,5/6,color='#fce7dc',zorder=-2)
                ax.text(.66,.935,'reserved',transform=ax.get_xaxis_transform(),ha='center',va='top',
                        color=danger,fontsize=8.5)
            ax.bar(center,count/s.n,width=.0285,color=color,linewidth=0,zorder=3)
            ax.set_xlim(edges[0],edges[-1])
            ax.set_ylim(0,.54 if k!=2 else .10)
            ax.set_yticks([0,.2,.4] if k!=2 else [0,.04,.08])
            ax.set_xticks([0,1/3,2/3] if j else [0,.5],['0','⅓','⅔'] if j else ['0','½'])
            ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
            ax.grid(axis='y',color='#e4eaee',lw=.8)
            ax.tick_params(length=0,pad=5)
            if k==0:
                ax.set_ylabel(['Two slots','Third slot reserved'][j],weight='bold',labelpad=10)
            if k==2:
                label=['FRB 20220912A','FRB 121102'][j]
            else:
                label='Fitted scale '+format(model['f'],'.4g')
            ax.set_title(f'{label}   ·   {s.n} pairs',loc='left',fontsize=10,color=muted,pad=9)
    fig.text(.5,.086,'Phase of the next gap relative to its prediction, in cycles',ha='center',weight='bold',fontsize=11)
    fig.text(.5,.035,'Bars show the share of pairs per bin. The sky panels use a finer vertical scale. Replays use the FAST cadence of FRB 20220912A.',
             ha='center',fontsize=9.5,color=muted)
    fig.savefig(HERE/'slots.png',dpi=150)
    plt.close(fig)

if __name__=='__main__':
    main()
