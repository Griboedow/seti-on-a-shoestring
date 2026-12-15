"""Spectroscopic timing, its independent optical check and both WISE seasons."""
from refine import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
f=pd.read_csv(ROOT/'fits.csv').query("mode=='joint' and band=='rv' and not elliptic").iloc[0]
o=pd.read_csv(ROOT/'optical.csv')
s=pd.read_csv(ROOT/'intervals.csv').query("model=='rv'").set_index('quantile')
blue,teal,amber,ink='#2e578a','#087e80','#b34a22','#142d45'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#9baec0','xtick.color':ink,'ytick.color':ink})
fig,(a,b,c)=plt.subplots(1,3,figsize=(13.25,4.95),gridspec_kw={'width_ratios':[1.1,1,1]})
fig.subplots_adjust(left=.065,bottom=.22,right=.977,top=.75,wspace=.36)
fig.text(.032,.93,'A tenth of a second per orbit matters over a decade',size=17.6,weight='bold')
fig.text(.033,.86,'For LHS 1817 the joint velocity fit changes the period by +0.108 s. The WISE and TESS measurements did not enter the fit.',size=11.)
a.set_title('82 radial velocities',loc='left',size=11.6,pad=10,weight='bold')
x=np.linspace(0,1,400)
a.plot(x,-f.amplitude*np.sin(2*np.pi*x),color=ink,lw=1.5,zorder=1)
for u,v,k,col in [(R,f.gaia_zero,'Gaia RVS',teal),(G,f.ground_zero,'Ground',amber)]:
    a.scatter((u.bjd-f.epoch)/f.period%1,u.rv-v,s=28,c=col,lw=.5,edgecolors='white',label=k,zorder=2)
a.grid(axis='y',color='#e4edf1',zorder=0)
a.set(xlim=(0,1),xticks=[0,.25,.5,.75,1],ylim=(-185,164),xlabel='Updated orbital phase',ylabel='Relative velocity (km/s)')
a.legend(loc='lower left',frameon=False,ncol=2,fontsize=8.7)
b.set_title('TESS optical double wave',loc='left',size=11.6,pad=10,weight='bold')
b.axhline(.25,ls='--',color=ink,lw=1)
i=np.arange(5)
b.axvspan(3.55,4.45,color='#e7f2ef')
b.vlines(i,o.start_phase,o.updated_phase,color='#9daebf',lw=1.1)
for y,col,label in [(o.start_phase,amber,'Published period'),(o.updated_phase,teal,'Velocity fit')]:
    b.scatter(i,y,c=col,s=42,edgecolors='white',lw=.6,zorder=3,label=label)
b.set_xticks(i,o.sector)
b.set(xlim=(-.48,4.48),ylim=(.24,.301),xlabel='Sector   ·   73 reserved',ylabel='Peak phase (cycles)')
b.legend(loc='upper left',frameon=False,fontsize=8.8)
c.set_title('WISE at 4.6 μm in 2010',loc='left',size=11.6,pad=10,weight='bold')
c.axvline(0,color=ink,ls='--',lw=1)
p=HARM.set_index('run').peak-1
old=np.array([p.four,p.three,np.average([p.four,p.three],weights=[WGT['four'],WGT['three']])])
for i,key in enumerate(['mar_W2','sep_W2','combined_W2']):
    y=2-i
    t_cycle=60*24*f.period
    c.plot(np.array([s.loc[.025,key],s.loc[.975,key]])*t_cycle,[y,y],color=teal,lw=1.2)
    c.plot(np.array([s.loc[.16,key],s.loc[.84,key]])*t_cycle,[y,y],color=teal,lw=3)
    c.scatter([old[i]*t_cycle,f[key]*t_cycle],[y+.17,y],s=40,c=[amber,teal],edgecolors='white',lw=.55,zorder=3)
c.set_yticks([0,1,2],['Both','Sep','Mar'])
c.set(xlabel='Peak relative to conjunction (min)',xlim=(-45,22),ylim=(-.47,2.52))
fig.text(.033,.062,'Zero points fitted separately. TESS peaks repeat every half orbit. WISE intervals show the middle 68% and 95% of group and scan resamples.',size=9.6)
fig.savefig(ROOT/'timing.png',dpi=180)
