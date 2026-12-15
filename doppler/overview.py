"""Show validation rank and sensitivity on the same row for every tested motion."""
from summarize import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

def render():
    m=pd.read_csv(ROOT/'manifest.csv')
    assert m.dp_id.nunique()==1190 and m.host.nunique()==10
    programs=m.groupby('proposal',as_index=False).agg(nights=('host','size'),exposure_s=('exptime','sum'))
    programs.to_csv(ROOT/'programmes.csv',index=False,lineterminator='\n')
    q=pd.read_csv(ROOT/'validation.csv')
    s=pd.read_csv(ROOT/'sensitivity.csv')
    rank=q.groupby(['planet','model']).validation.min().sort_values()
    matrix=s.pivot(index=['planet','model'],columns='amplitude',values='passed_80').loc[rank.index]
    labels=[name.replace('pi Men','π Men')+('' if model=='circular' else '  ·  '+model) for name,model in rank.index]
    ink='#122e47';teal='#007368'
    plt.rcParams.update({'text.color':ink,'font.size':10,'axes.labelcolor':ink,
        'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':'white','axes.spines.top':False,'axes.spines.right':False})
    fig,(a,b)=plt.subplots(1,2,figsize=(11.8,7.9),gridspec_kw={'width_ratios':[1,1.1],'wspace':.09})
    fig.subplots_adjust(left=.208,right=.965,top=.793,bottom=.175)
    fig.text(.028,.929,'Do narrow optical lines follow a planet?',size=19,weight='bold')
    fig.text(.028,.885,'HARPS    /    1,190 observing nights across 10 stars    /    13 planets and 16 orbital models',size=11)
    a.set_title('Five predictions per orbit',size=12,fontweight='bold',loc='left')
    b.set_title('Artificial lines recovered out of 20',size=12,fontweight='bold',loc='left')
    for i,(name,model) in enumerate(rank.index):
        r=q[(q.planet==name)&(q.model==model)].sort_values('validation')
        if i%2==0:a.axhspan(i-.5,i+.5,color='#f2f5f8')
        a.scatter(-np.log10(r.validation.iloc[1:]),np.full(4,i),s=30,color='#a5b7c8',ec='white',linewidth=.5)
        a.scatter(-np.log10(r.validation.iloc[:1]),[i],s=51,color=teal,ec='white',linewidth=.65)
    a.axvline(-np.log10(.05/80),color='#c4541e',ls='--',lw=1.6)
    a.set_yticks(range(len(labels)),labels)
    a.set_xticks([0.,1.,2.,3.,-np.log10(.05/80)],['1','0.1','0.01','0.001',''])
    a.set_xlim(-.15,3.54)
    a.set_ylim(len(labels)-.5,-.5)
    a.tick_params(axis='both',length=0,pad=7)
    a.set_xlabel('Upper rank fraction   →   stronger to the right',labelpad=9)
    cmap=LinearSegmentedColormap.from_list('recover',['#f0f3f6','#b7dfd9','#006c65'])
    b.imshow(matrix,aspect='auto',cmap=cmap,vmin=0,vmax=20)
    b.set_xticks(range(len(matrix.columns)),[f'{100*x:g}%' for x in matrix.columns])
    b.tick_params(axis='both',length=0,pad=7)
    b.set_yticks([])
    b.set_xlabel('Peak as a fraction of local stellar flux before smearing',labelpad=9)
    for j in np.arange(1,len(matrix.columns)):b.axvline(j-.5,color='white',lw=1.3)
    for i in np.arange(1,len(matrix)):b.axhline(i-.5,color='white',lw=1.3)
    for i,row in enumerate(matrix.to_numpy()):
        for j,n in enumerate(row):
            b.text(j,i,str(n),ha='center',va='center',fontsize=9.6,color='white' if n>=15 else ink)
    fig.text(.029,.059,'The best of five predictions is green. The dashed line marks 0.05 / 80. Each dot uses the weaker of the wavelength and timing tests.',size=9.5)
    fig.text(.029,.032,'Repeated rows for the same planet use different orbits on the same spectra. Injection tests assume that the orbital model is correct.',size=9.5)
    fig.savefig(ROOT/'survey.png',dpi=180,facecolor='white')
    plt.close(fig)
if __name__=='__main__':render()
