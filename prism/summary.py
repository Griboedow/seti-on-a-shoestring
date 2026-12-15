"""Verify the frozen cross-telescope comparisons and plot the same-clock recoveries."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
def read(name):return pd.read_csv(ROOT/(name+'.csv'))
def combined(name):return pd.concat([read(name),read('carmenes_'+name)],ignore_index=True)
m=read('manifest')
assert len(m)==m.dp_id.nunique()==167 and set(m.dp_id)==set(read('selection').dp_id)
assert (m.max_abs_difference_m_s<5.).all()
pred=read('predictions').set_index('planet')
data=combined('checked')
obs=data[(data.split=='all')&(data.n>0)].set_index('planet').loc[pred.index]
assert obs.n.sum()==230 and (obs.q==pred.q).all() and (abs(obs.phi-pred.phi)<1.e-10).all()
assert not obs.passed.any() and len(obs)==3
inj=combined('injections')
allobs=pd.concat([obs.reset_index(),inj],ignore_index=True)
adj=np.minimum(1.,3*np.maximum(allobs.p_delay,allobs.p_velocity))
np.testing.assert_allclose(adj,allobs.adjusted_3)
assert ((allobs.minimum>0)&allobs.beats_controls&(adj<=.05)).eq(allobs.passed).all()
assert (inj.passed==(inj.amplitude>=.0003)).all()
n=combined('nightly')
for name,v in n.groupby('planet'):
    r=obs.loc[name]
    assert len(v)==r.n
    np.testing.assert_allclose(v[['blue','red']].sum(),[r.blue,r.red],atol=2.e-8)
    np.testing.assert_allclose([v.omission_minimum.min(),v.omission_minimum.max()],
                               [r.omission_low,r.omission_high],atol=2.e-7)
print('Verified',len(n),'nights and',len(inj),'injected clocks')
colors=['#007c72','#b95726','#235c9d']
ink='#183047'
muted='#53697b'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':muted,'ytick.color':muted,
                    'font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c6d1d8'})
fig,(a,b)=plt.subplots(1,2,figsize=(11.8,5.25),gridspec_kw={'width_ratios':[1.1,1.]})
fig.subplots_adjust(left=.085,right=.97,bottom=.22,top=.75,wspace=.31)
fig.text(.032,.93,'The optical patterns did not travel between telescopes',fontsize=18,weight='bold')
fig.text(.032,.855,'Three forecasts from HARPS tested at the VLT and Calar Alto  /  230 nightly spectra',fontsize=12,color=muted)
a.set_title('The weaker of the two colour responses',loc='left',fontweight='bold',pad=12,fontsize=11.5)
b.set_title('Could we recover the same clock?',loc='left',fontweight='bold',pad=12,fontsize=11.5)
a.axhline(0,color='#8798a6',lw=1,ls=':')
for i,(name,col) in enumerate(zip(pred.index,colors)):
    u,v=pred.loc[name,'minimum'],obs.loc[name,'minimum']
    a.plot([i-.15,i+.15],[u,v],color=col,lw=2)
    a.scatter(i-.15,u,facecolor='white',edgecolor=col,s=58,zorder=3,lw=1.6)
    a.scatter(i+.15,v,color=col,s=58,zorder=3)
    a.text(i-.15,u+.21,f'{u:+.2f}',ha='center',color=col,fontsize=10)
    a.text(i+.15,v-.32,f'{v:+.2f}',ha='center',color=col,fontsize=10)
    y=inj[(inj.planet==name)&(inj.amplitude<=.001)].sort_values('amplitude')
    b.plot(y.amplitude*100,y.adjusted_3,marker=['o','s','^'][i],mec='white',ms=7,lw=1.8,color=col,label=name)
a.set(xlim=(-.55,2.55),ylim=(-2.2,1.9),xticks=[0,1,2],
      xticklabels=['LHS 1140 c\nESPRESSO','K2-18 b\nCARMENES','L 98-59 b\nESPRESSO'],ylabel='Local noise units')
b.set(yscale='log',xscale='log',xlabel='Injected peak per line  /  % of local continuum',
      ylabel='Adjusted upper rank',xlim=(.008,.12),ylim=(.00008,1.65))
b.set_xticks([.01,.03,.05,.1],['0.01','0.03','0.05','0.10'])
b.minorticks_off()
b.axhline(.05,ls=':',lw=1,color=muted)
b.text(.105,.066,'Cut at 0.05',ha='right',color=muted,fontsize=9)
b.legend(loc='lower left',frameon=False,borderaxespad=.15,fontsize=9.5)
fig.text(.066,.039,'Open circles show the later HARPS spectra. Filled circles show each follow-up instrument. Lines on the right use exact injected phases.',color=muted,fontsize=9.5)
fig.savefig(ROOT/'comparison.png',dpi=180,facecolor='white')
plt.close(fig)
