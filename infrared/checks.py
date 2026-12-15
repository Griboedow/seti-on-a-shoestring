"""Reproduce the W3 stack, a shifted-aperture control and the diagnostic plot."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze import MODELS, TEMP, ROOT
from cutouts import frames, image_path, measure

def hotter_control():
    # Keep the original groups and quality selection, relax only the T bound.
    import analyze as a
    a.TEMP=np.arange(180.,2001.)
    a.MODELS=a.synth()
    panels=[]
    for tag in ('local','motion'):
        z=pd.read_csv(ROOT/(tag+'_screen.csv'))
        z=z.loc[z.selected & z.w3_test & z.j_test].copy()
        z=a.assess(z.drop(columns=['selected','bands','n_bands','w3_test','j_test','T12',
                                    'W3_pred','J_pred','k_wise','k_all','T_all']))
        z['group']=tag
        panels.append(z[['group','name','bands','T_all','k_all']])
    pd.concat(panels).to_csv(ROOT/'hotter_control.csv',index=False,float_format='%.6g')

def stack(x):
    p=x.pred_snr.to_numpy()
    y=x.snr.to_numpy()
    idx=np.random.default_rng(116).integers(0,len(p),size=(12000,len(p)))
    a=(p@y)/(p@p)
    boot=np.sum((p*y)[idx],axis=1)/np.sum((p*p)[idx],axis=1)
    return {'n':len(x),'scale':float(a),'bootstrap_95':np.quantile(boot,[.025,.975]).tolist(),
            'max_snr':float(y.max()),'pred_snr_at_least_5':int((p>=5).sum())}

def diagnostic():
    df=pd.read_csv(ROOT/'local_screen.csv')
    d=df[df.selected & df.w3_test & df.j_test].copy()
    s=d[d.name.str.startswith('SIMP J013656')].iloc[0]
    fig,ax=plt.subplots(1,2,figsize=(11,4.7))
    fig.subplots_adjust(left=.077,right=.977,top=.76,bottom=.22,wspace=.25)
    fig.patch.set_facecolor('#f9fafc')
    for a in ax:
        a.set_facecolor('#f9fafc')
        a.spines[['right','top','left','bottom']].set_visible(False)
        a.grid(True,color='#e1e6ed',linewidth=.75)
        a.set_axisbelow(True)
        a.tick_params(axis='both',labelsize=9,length=0,pad=6,colors='#385366')
        a.set_xlabel('W1 − W2, mag',fontsize=10,color='#213d50')
        a.set_xlim(.5,4.2)
    grey='#38677d'
    orange='#c06422'
    red='#bd3049'
    for a,by,obs,star in [(ax[0],'W3',d.W2-d.W3,s.W2-s.W3),
                          (ax[1],'JM',d.JM.fillna(d.J)-d.W2,s.JM-s.W2)]:
        a.plot(MODELS['W1'],MODELS[by]*(-1 if by=='W3' else 1),color=orange,lw=2.3,zorder=3)
        a.scatter(d.W1-d.W2,obs,c=grey,s=22,alpha=.72,linewidths=.3,edgecolors='white',zorder=4)
        a.scatter(s.W1-s.W2,star,c=red,s=56,edgecolors='white',linewidths=.9,zorder=5)
        a.annotate('SIMP 0136',(s.W1-s.W2,star),xytext=(1.68,3.8 if by=='W3' else 12),fontsize=9,
                   color=red,arrowprops=dict(arrowstyle='-',lw=1,color=red,shrinkB=5))
    ax[0].set_ylabel('W2 − W3, mag',fontsize=10,color='#213d50')
    ax[1].set_ylabel('J − W2, mag',fontsize=10,color='#213d50')
    ax[0].set_ylim(-.3,6.65)
    ax[1].set_ylim(-1,34)
    ax[0].set_title('WISE photometry at 3.4–12 μm',loc='left',size=11,color='#193646',pad=10)
    ax[1].set_title('Cross-check in the J band near 1.25 μm',loc='left',size=11,color='#193646',pad=10)
    fig.text(.055,.923,'Three bands can mimic a single-temperature radiator',fontsize=16,weight='bold',color='#173345')
    fig.text(.055,.853,'The same 45 objects from the 20 pc census appear in both panels.',fontsize=11,color='#4f6577')
    fig.text(.055,.055,'●  Archive photometry',color=grey,fontsize=9.7)
    fig.text(.29,.055,'━  Single-temperature blackbody',color=orange,fontsize=9.7)
    fig.text(.65,.055,'The plotted model uses the MKO J filter.',color='#4f6577',fontsize=9)
    fig.savefig(ROOT/'color_test.png',dpi=180)
    plt.close(fig)

if __name__=='__main__':
    x=pd.read_csv(ROOT/'forced_w3.csv')
    # Omit temperature estimates clipped at either model-grid endpoint.
    good=x[(x.T12>TEMP.min()) & (x.T12<TEMP.max())]
    result={'interior':stack(good),'interior_missing_J':stack(good[~good.J_available]),
            'all':stack(x),'missing_J':stack(x[~x.J_available])}
    k,cal=frames()
    # Nearby offsets, measured in pixels of the same cutout with a new sky estimate.
    offsets=[]
    for a,b in [(14,0),(-14,0),(0,14),(0,-14),(14,14),(-14,-14),(-14,14),(14,-14)]:
        row=x.copy()
        vals={}
        for _,z in k.iterrows():
            path=image_path(z._RA,z._DE)
            w=WCS(fits.getheader(path))
            u,v=w.world_to_pixel_values(z._RA,z._DE)
            center=w.pixel_to_world_values(u+a,v+b)
            f,e=measure((z._RA,z._DE),center)
            vals[z.Candid]=f/e
        row['snr']=row.Candid.map(vals)
        y=row.loc[good.index]
        offsets.append(float((y.pred_snr@y.snr)/(y.pred_snr@y.pred_snr)))
    result['interior_offset_scales']=offsets
    print(result)
    (ROOT/'stack.json').write_text(json.dumps(result,indent=2)+'\n')
    diagnostic()
    hotter_control()
