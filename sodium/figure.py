"""Plot the contrasts before and after the prespecified positive control."""
from persistence import ROOT,pd,np,read
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ink='#172c44'
teal='#087d75'
rust='#c05125'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#c3d1db',
                     'xtick.color':'#3e5366','ytick.color':'#3e5366','font.size':10})
q=read('comparison.csv')
q=q[q.both].reset_index(drop=True)
target=pd.read_csv(ROOT.parent/'edge/thresholds.csv').set_index('epoch').loc[['dr1','qr3'],'contrast'].to_numpy()
meas=q[['dr1_contrast','qr3_contrast']].to_numpy()
added=(1.+meas)*(1.+target)-1.
assert np.all(((added>=target).all(1))==q.injected)
fig,axes=plt.subplots(1,2,figsize=(10.4,5.3),sharex=True,sharey=True)
fig.subplots_adjust(left=.085,right=.97,bottom=.20,top=.75,wspace=.115)
fig.text(.053,.91,'Does the red rise persist in similar stars?',size=18,weight='bold')
fig.text(.053,.85,'31 M5 dwarfs   /   SPHEREx   /   Flux above 4.80 μm relative to the shorter wavelengths on detector 6',size=10.6)
for a,v,title in zip(axes,[meas,added],['Measured','After adding the LHS 1817 rise']):
    x,y=100.*target
    passed=(v>=target).all(1)
    a.fill_between([x,8],[y,y],[8,8],color='#e0f3ef')
    a.axvline(x,color=rust,lw=1.,ls='--')
    a.axhline(y,color=rust,lw=1.,ls='--')
    a.scatter(100.*v[:,0],100.*v[:,1],s=39,color=np.where(passed,teal,ink),ec='white',lw=.8,zorder=3)
    a.scatter([x],[y],c=rust,s=116,marker='*',zorder=4)
    a.text(.04,.90,f'{passed.sum()} of {len(q)} pass',transform=a.transAxes,weight='bold',size=11,color=teal)
    a.set_xlim(-4.3,8.0)
    a.set_ylim(-4.3,8.0)
    a.set_title(title,loc='left',size=11.2,weight='bold')
    a.grid(alpha=.12)
    a.spines[['top','right']].set_visible(False)
    a.set_xlabel('DR1 rise (%)')
axes[0].set_ylabel('QR3 rise (%)')
axes[0].text(x-.24,y+.45,'LHS 1817',ha='right',color=rust)
fig.text(.055,.041,'The shaded region requires both measured rises to reach the binary’s values.',size=10)
fig.savefig(ROOT/'releases.png',dpi=166)
