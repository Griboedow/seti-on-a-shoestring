"""Plot the changes in the original sample, without showing a new selection."""
from filters import HERE,SCR,np,pd
import os
os.environ.setdefault('MPLCONFIGDIR',str(SCR/'mpl'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

INK,SLATE,TEAL,ORANGE,BLUE,FAINT = '#182d3e','#496176','#00786d','#c64b23','#335d99','#bccbd5'
plt.rcParams.update({'font.size':10.2,'axes.spines.right':False,'axes.spines.top':False,
                    'axes.labelcolor':INK,'xtick.color':SLATE,'ytick.color':SLATE,'text.color':INK,
                    'axes.edgecolor':'#cbd7df','axes.titleweight':'bold','axes.titlepad':11,
                    'legend.fontsize':9.2,'legend.frameon':False})


def frame(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e7edf1')


def run():
    score = pd.read_csv(HERE/'scores.csv').query("group=='all'").set_index('split')
    frozen = pd.read_csv(HERE/'frozen.csv')
    sign = pd.read_csv(HERE/'signs.csv').query("sample=='direct' and comparison=='delta'")
    cond = pd.read_csv(HERE/'conditions.csv').set_index(['split','third'])
    fig,axes = plt.subplots(2,2,figsize=(11.6,8.0))
    fig.subplots_adjust(left=.085,right=.98,top=.942,bottom=.12,wspace=.265,hspace=.46)
    for ax in axes.flat:
        frame(ax)
    for ax,phase,title in zip(axes[0],['early','late'],['A   Q0–8 selection','B   Q9–17 check']):
        d = pd.read_csv(HERE/f'{phase}.csv').query('eligible')
        f = frozen[(frozen.split==phase)&frozen.eligible]
        top = f[f.kic==5792202]
        bounds = np.ceil(max(d.median_z.abs().max(),d.line_z.abs().max())+.15)
        ax.set(xlim=(-bounds,bounds),ylim=(-bounds,bounds),
               xlabel='Running median score (z)',ylabel='Local line score (z)')
        ax.plot([-bounds,bounds],[-bounds,bounds],color=SLATE,ls='--',linewidth=.9)
        ax.axhline(0,color=SLATE,linewidth=.7,alpha=.5)
        ax.axvline(0,color=SLATE,linewidth=.7,alpha=.5)
        ax.scatter(d.median_z,d.line_z,s=11,alpha=.50,c=TEAL,linewidths=0)
        ax.scatter(f.median_z,f.line_z,s=45,c=ORANGE,edgecolor='white',linewidth=.6)
        ax.scatter(top.median_z,top.line_z,marker='*',s=170,c=INK,edgecolor='white',linewidth=.6,zorder=3)
        ax.set_title(title,loc='left')
        ax.text(.03,.94,'ρ = %.2f   ·   %d directions'%(score.loc[phase,'spearman'],len(d)),
                color=SLATE,va='top',transform=ax.transAxes,fontsize=9.4)
    legend = [Line2D([],[],marker=m,linestyle='none',color=c,markersize=z,label=t)
              for c,m,z,t in [(TEAL,'o',5,'Eligible'),(ORANGE,'o',6,'Frozen ten'),(INK,'*',10,'Kepler-27 d to c')]]
    axes[0,0].legend(handles=legend,loc='lower right',handletextpad=.1,fontsize=8.5)
    a,b = axes[1]
    a.set_title('C   Sign of the filter change',loc='left')
    b.set_title('D   Sensitivity to local slopes',loc='left')
    a.axhline(50,color=SLATE,linestyle=':',lw=1)
    for j,(phase,label,col) in enumerate([('early','Q0–8',TEAL),('late','Q9–17',BLUE)]):
        x = sign[sign.split==phase].set_index('side').loc[['up','down']]
        i = np.arange(2)+j*2
        a.bar(i-.18,100*x.agree,width=.36,color=col,label=label)
        a.bar(i+.18,100*x['null'],width=.36,color=FAINT,label='Shifted slope' if not j else None)
        v = cond.loc[phase].loc[['lower','middle','upper']].mean_moved
        bars = b.bar(np.arange(3)+(j-.5)*.37,100*v,color=col,width=.37,label=label)
        b.bar_label(bars,fmt='%.1f',padding=3,fontsize=9)
    a.set(ylim=(0,114),yticks=[0,25,50,75,100],ylabel='Agreement with the predicted sign (%)',
          xticks=range(4),xticklabels=['Q0–8\npositive','Q0–8\nnegative','Q9–17\npositive','Q9–17\nnegative'])
    a.legend(loc='upper center',ncol=3,fontsize=8.5,columnspacing=1.2)
    b.set(ylabel='Directions with |Δz| ≥ 1 (%)',xticks=range(3),xticklabels=['Lower','Middle','Upper'],
          xlabel='Hosts grouped by frequency of predicted shifts')
    b.set_ylim(0,100*cond.mean_moved.max()*1.28)
    b.legend(loc='upper left')
    fig.text(.085,.028,'C   Median minus line residual at potential alignments, split by predicted bias sign.   '
             'D   Each host counts equally. Adjacent exposures are correlated.',color=SLATE,fontsize=9)
    fig.savefig(HERE/'audit.png',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    run()
