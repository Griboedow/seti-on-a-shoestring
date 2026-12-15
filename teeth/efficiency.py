"""Plot measured recovery and the deterministic response of a gapped spectrum."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
def read(name):return pd.read_csv(ROOT/(name+'.csv'))
t=read('efficiency')
a=read('sidebands')
w=read('window')
blue,teal,orange,ink,muted='#1e5d97','#007564','#bf542b','#142d40','#526d7d'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':muted,'ytick.color':muted,
                    'font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c6d1d8'})
fig=plt.figure(figsize=(11.8,5.55))
gs=fig.add_gridspec(2,2,left=.078,right=.966,top=.75,bottom=.18,wspace=.32,hspace=.22)
p=fig.add_subplot(gs[:,0])
b=fig.add_subplot(gs[0,1])
h=fig.add_subplot(gs[1,1],sharex=b)
fig.text(.032,.93,'One regular spectrum can look like several clocks',fontsize=18,weight='bold')
fig.text(.032,.854,'448 injections on real stellar backgrounds  /  the search kept three candidate delays per orbit',fontsize=12,color=muted)
p.set_title('Recovering the fundamental spacing',loc='left',pad=12,weight='bold',fontsize=11.5)
b.set_title('Extra peaks in the validation spectra',loc='left',pad=12,weight='bold',fontsize=11.5)
for key,title,col,marker in [('known','Known phase and delay',blue,'o'),('blind','Blind search',orange,'s')]:
    p.plot(t.amplitude[1:]*100,t[key][1:],label=title,marker=marker,color=col,mec='white',ms=7,lw=2)
p.set(xscale='log',xlabel='Peak of each injected line  /  % of local continuum',
      ylabel='Confirmed at the right spacing  /  64',yticks=[0,16,32,48,64],ylim=(-2,69))
p.set_xticks(t.amplitude[1:]*100,['0.01','0.03','0.1','0.3','1','3','10'])
p.minorticks_off()
p.grid(axis='y',color='#dfe6ed',lw=.8)
p.legend(frameon=False,loc='lower right')
x=a.abs_bins
b.hist(x,bins=np.arange(102.5,233.5),color=blue)
b.text(129,45,'106 of 160 extra peaks land\n116–117 bins from a clock\nor one of its harmonics.',va='center',color=blue,fontsize=10)
b.set_ylabel('Count')
b.tick_params(labelbottom=False)
b.set_xlim(103,230)
h.plot(w.bin,w.minimum,lw=1.5,color=teal)
h.set(ylim=(-.039,.078),xlabel='Distance in Fourier bins',ylabel='Response')
h.text(138,.062,'Spectral window alone',color=teal,fontsize=10)
h.axhline(0,color='#b5c5ce',lw=.8,ls=':')
for ax in [b,h]:ax.axvline(116,color=orange,lw=1,ls=':')
fig.text(.055,.042,'The window calculation uses the two wavelength bands and the fixed masks. The right panels show the region near the first large side peaks.',fontsize=9.6,color=muted)
fig.savefig(ROOT/'recovery.png',dpi=180,facecolor='white')
plt.close(fig)
