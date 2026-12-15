"""Plot the measured field, empirical controls and locked primary predictions."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.colors import AsinhNorm
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from retrieve import ROOT,DATA

def run():
    ink='#17374b'
    blue='#187799'
    orange='#c45324'
    green='#128168'
    plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.spines.right':False,
        'axes.spines.top':False,'axes.titleweight':'bold','axes.edgecolor':'#adbcc3',
        'xtick.color':ink,'ytick.color':ink,'font.size':10})
    fig,ax=plt.subplots(1,3,figsize=(14.5,5.25),gridspec_kw={'width_ratios':[1.06,1.08,1.1]})
    fig.subplots_adjust(left=.06,right=.98,bottom=.22,top=.75,wspace=.31)
    fig.text(.055,.91,'LHS 1817 at 24 µm, before WISE',fontsize=20,weight='bold')
    fig.text(.055,.835,'Spitzer saw more light than in similar M dwarfs, but less than predicted by a steady grey ring.',fontsize=12)
    f=pd.read_csv(ROOT/'positions.csv').iloc[0]
    a,h=fits.getdata(DATA/f.file,header=True)
    n,e=np.mgrid[-34:34.1:.25,-34:34.1:.25]
    x,y=WCS(h).world_to_pixel_values(f.ra08+e/3600/np.cos(np.deg2rad(f.dec08)),f.dec08+n/3600)
    data=map_coordinates(np.nan_to_num(a,nan=np.nanmedian(a)),[y,x],order=1)
    data-=np.median(data)
    target=ax[0]
    target.imshow(data,origin='lower',extent=(-34,34,-34,34),cmap='magma',
                  norm=AsinhNorm(.13,vmin=-.12,vmax=4.8))
    target.set(xlim=(32,-32),ylim=(-32,32),xlabel='East (arcsec)',ylabel='North (arcsec)')
    target.set_title('Spitzer on 21 October 2008',loc='left',pad=10)
    target.add_patch(Circle((0,0),13,fill=False,color='white',lw=1.15))
    star=pd.read_csv(ROOT.parent/'shortwave'/'hosts'/'allwise.csv')
    c=star[star.id==1005873614080407296].sort_values('offset').iloc[1]
    de=(c.ra-f.ra08)*3600*np.cos(np.deg2rad(f.dec08))
    dn=(c.dec-f.dec08)*3600
    target.scatter(de,dn,marker='x',s=65,lw=1.7,color='#72f8ee')
    target.text(29,-24,'×  Neighbour',color='#72f8ee',fontsize=10,weight='bold')
    target.text(29,24,'13″ aperture',color='white',fontsize=10,weight='bold')
    p=pd.read_csv(ROOT/'control_stars.csv').query('used')
    s=p[p.id==1005873614080407296].iloc[0]
    controls=p[(p.id!=s.id)&((p.color-s.color).abs()<=.1)]
    ref=ax[1]
    ref.set_title('14 matched stars and LHS 1817',loc='left',pad=10)
    ref.set(xlim=(2.76,3.0),ylim=(5.4,9.25),xlabel='Gaia BP − RP (mag)',ylabel='MIPS profile flux scaled to target Ks (mJy)')
    ref.axhline(controls.psf_scaled.median(),ls='--',lw=1,color=blue)
    ref.scatter(controls.color,controls.psf_scaled,color=blue,s=35,alpha=.86,lw=0)
    ref.scatter(s.color,s.psf_scaled,marker='D',s=55,color=orange)
    ref.text(s.color+.009,s.psf_scaled-.04,'LHS 1817',color=orange,weight='bold')
    ref.text(2.77,5.60,'Median 6.51 mJy',color=blue,weight='bold')
    c=pd.read_csv(ROOT/'comparison.csv').query('band==24').set_index('model')
    t=ax[2]
    t.set_title('Test of the fixed predictions',loc='left',pad=10)
    for i,(tag,label,col) in enumerate([('grey_edge','Stars + steady ring',blue),
                                        ('measured','Spitzer aperture',orange),
                                        ('photosphere','Stars only',green)]):
        x,y=(c.loc[tag,'nominal_mJy'],c.loc[tag,'prediction_scale']) if tag in c.index else (
            c.measured_mJy.iloc[0],c.measurement_scale.iloc[0])
        t.errorbar(x,2-i,xerr=y,fmt='o',ms=7,lw=2,capsize=4,color=col)
        t.text(5.78,2-i+.25,f'{label}   {x:.2f}',color=col,weight='bold')
    t.set(xlim=(5.6,12.4),ylim=(-.4,2.7),xlabel='Nominal MIPS flux density (mJy)',yticks=[])
    t.spines['left'].set_visible(False)
    fig.text(.055,.048,'The centre panel uses the SEIP catalogue. The right panel uses our image aperture with a systematic error allowance. All Spitzer data come from one visit.',fontsize=9.9)
    fig.savefig(ROOT/'spitzer.png',dpi=150,facecolor='white')
    plt.close(fig)

if __name__=='__main__':
    run()
