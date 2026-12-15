"""Plot measured peaks and after-the-fact injections at identical timestamps."""
from detect import ROOT,pd,np,curves,pulse,STEP
from retrieve import archive
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

z=pd.read_csv(ROOT/'validation.csv')
pred=pd.read_csv(ROOT/'predictions.csv')
power=pd.read_csv(ROOT/'injections.csv')
q=z[z.measured].merge(power[power.kind=='exact'],on='tic',suffixes=('','_in'),validate='one_to_one')
assert len(q)==88 and q.tic.is_unique
r=q.loc[q.rank_p.idxmin()]
p=pred.set_index('tic').loc[r.tic]
with np.load(archive.lcpath(int(r.tic),int(p.sector)),allow_pickle=False) as data:
    t,y=curves(data)
    crowd=data['crowd'].item()
w=p.minutes/1440.
keep=abs(t-p.bjd)<=3.*w
x=(t[keep]-p.bjd)/w
m=np.column_stack([x**0,x,x*x,pulse(x,STEP/w)])
coef=np.linalg.lstsq(m,y[keep],rcond=None)[0]
flat=(y[keep]-m[:,:3]@coef[:3])/coef[0]/[1.,crowd]
np.testing.assert_allclose(coef[-1]/coef[0]/[1.,crowd],[r.pdc,r.sap],rtol=1.e-7)

ink='#172F47'
dim='#486176'
teal='#087D76'
clay='#B34D16'
blue='#356BB6'
grid='#DDE6EB'
plt.rcParams.update({'text.color':ink,'font.family':'DejaVu Sans','font.size':10,
                     'axes.labelcolor':dim,'xtick.color':dim,'ytick.color':dim,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.bottom':False,'axes.spines.left':False})
fig,(a,b)=plt.subplots(1,2,figsize=(12.7,5.25),gridspec_kw={'width_ratios':[1.2,1]})
fig.subplots_adjust(left=.075,bottom=.2,right=.978,top=.75,wspace=.25)
fig.text(.032,.93,'No flare returned at the predicted strength',fontsize=18,weight='bold')
fig.text(.032,.862,'107 predicted crossings     /     88 with coverage     /     47 of 88 injected signals recovered',fontsize=11,color=dim)
for ax in [a,b]:
    ax.set_axisbelow(True)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis='y',color=grid,linewidth=.8)
    ax.axhline(0,color=dim,lw=.8)
a.set_title('A     Brightness at the predicted times',loc='left',size=12,pad=12,weight='bold')
s=q.sort_values('height')
x1=np.arange(1,89)
a.axhspan(.5,2,color='#f5ecd9',alpha=.8)
a.text(43,1.67,'Expected range',ha='center',color='#835322')
a.axhline(1,color='#B38D50',ls='--',lw=.8)
for suffix,name,color,marker in [('_in','With injection',teal,'D'),('','Observed',blue,'o')]:
    a.scatter(x1,np.minimum(s['pdc'+suffix],s['sap'+suffix])/s.height,
              s=20,linewidth=.2,edgecolor='white',label=name,c=color,marker=marker,zorder=3)
a.set(xlim=(0,89),ylim=(-.65,2.03),xticks=[1,20,40,60,80,88],yticks=[-.5,0,.5,1,1.5,2])
a.set_ylabel('Smaller fitted peak / forecast',labelpad=9)
a.set_xlabel('Stars ordered by predicted amplitude',labelpad=8)
a.legend(loc='lower center',bbox_to_anchor=(.5,-.295),ncol=2,frameon=False)
b.set_title(f'B     Best local rank  ·  TIC {int(r.tic)}',loc='left',size=12,pad=12,weight='bold')
dt=np.linspace(-30.,30.,512)
b.plot(dt,100*p.height*pulse(dt/p.minutes,STEP/w),c=clay,label='Prediction',lw=2.)
b.plot(x*p.minutes,100*flat[:,0],color=blue,lw=.9,marker='o',ms=4,label='Corrected')
b.scatter(x*p.minutes,100*flat[:,1],facecolors='none',edgecolors=teal,linewidth=.9,s=36,label='Raw')
b.set(xlim=(-31.,31.),ylim=(-3,10.5),yticks=np.arange(-2,11,2))
b.set_ylabel('Local change (%)',labelpad=6)
b.set_xlabel('Minutes from closest approach',labelpad=8)
b.legend(loc='lower center',bbox_to_anchor=(.5,-.295),ncol=3,frameon=False,columnspacing=1.2,handlelength=1.3)
fig.savefig(ROOT/'repeats.png',dpi=155,facecolor='white')
print('Range',np.min(np.minimum(s.pdc,s.sap)/s.height),np.max(np.minimum(s.pdc_in,s.sap_in)/s.height))
