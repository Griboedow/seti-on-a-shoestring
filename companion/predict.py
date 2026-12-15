"""Conditional blackbody and position predictions, in the Vega system."""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table
from astropy.constants import c,h,k_B
from spatial import ROOT,DATA,TWINS,A,B,stars,qstar,sky

def planck(w,t):
    """Frequency-density shape at wavelengths in microns."""
    return w**-3/np.expm1(h.value*c.value*1.e6/(k_B.value*w*t))

def responses():
    v=fits.getdata(DATA/'alpha_lyr_stis_011.fits')
    wa=v['WAVELENGTH'].astype(float)
    vega=v['FLUX'].astype(float)*wa**2/(c.value*1.e10)*1.e23
    result={}
    for band in [2,3,4]:
        wave,response,_=np.loadtxt(DATA/f'RSR-W{band}.txt').T
        weight=response/wave
        norm=np.trapezoid(np.interp(wave,wa*1.e-4,vega)*weight,wave)
        result[band]=(wave,weight/norm)
    return result

def synthetic(res,t):
    return {b:np.trapezoid(planck(w,t)*weight,w) for b,(w,weight) in res.items()}

def run():
    res=responses()
    d=Table.read(DATA/'allwise.tbl',format='ascii.ipac').to_pandas().set_index('designation')
    a=d.loc['J211627.95-283038.6']
    b=d.loc['J211627.10-282955.7']
    q=pd.read_csv(ROOT/'robust.csv').iloc[0].star
    zp=10**(-.4*a.w4mpro)/a.w4flux
    f4,e4,lim4=b.w4flux*zp,b.w4sigflux*zp,10**(-.4*b.w4mpro)
    assert abs((f4+2*e4)/lim4-1)<.01
    f3a=10**(-.4*a.w3mpro)
    f3_star=qstar*f3a
    f3_extra=(q-qstar)*f3a
    f2=10**(-.4*b.w2mpro)
    field=Table.read(DATA/'field.tbl',format='ascii.ipac').to_pandas()
    field=field[field.dist>=150]
    counts=[]
    for limit in [11.,-2.5*np.log10(f3_extra),12.]:
        sel=field[field.w3mpro<=limit]
        for rad in [1,2,3]:
            expected=len(sel)*rad**2/(1800**2-150**2)
            counts.append(dict(w3_limit=limit,radius_arcsec=rad,catalogue_count=len(sel),
                               clean_snr5=int(((sel.cc_flags.str[2]=='0')&(sel.w3snr>=5)).sum()),
                               expected_per_position=expected,expected_for_780_equivalent=780*expected))
    pd.DataFrame(counts).to_csv(ROOT/'alignments.csv',index=False,float_format='%.8g')
    rows=[]
    for ts in [3000,3400,4000]:
        s=synthetic(res,ts)
        for t in [100,125,150,175,200,225,250,300,400,500,600,800,1000,1200]:
            r=synthetic(res,t)
            norm=f3_extra/r[3]
            bb=norm*planck(np.array([5.,10.,12.8,15.,21.]),t)*1000
            pred=f3_star*s[4]/s[3]+norm*r[4]
            rows.append(dict(star_K=ts,extra_K=t,w2_fraction=norm*r[2]/f2,
                w4_model_mag=-2.5*np.log10(pred),w4_limit_mag=b.w4mpro,
                w4_model_over_limit=pred/lim4,w4_difference_in_errors=(pred-f4)/e4,
                extra_mJy_5=bb[0],extra_mJy_10=bb[1],extra_mJy_12p8=bb[2],
                extra_mJy_15=bb[3],extra_mJy_21=bb[4]))
    phot=pd.DataFrame(rows)
    phot.to_csv(ROOT/'thermal.csv',index=False,float_format='%.7g')
    print(phot[phot.star_K==3400].round(3).to_string(index=False))
    gaia=pd.read_csv(TWINS/'gaia.csv').set_index('Source').loc[B]
    positions=[]
    for yr in [2010.5,2016.,2026.5,2027.5,2030.,2035.,2040.]:
        ra=gaia.RA_ICRS+(yr-2016)*gaia.pmRA/3.6e6/np.cos(np.radians(gaia.DE_ICRS))
        dec=gaia.DE_ICRS+(yr-2016)*gaia.pmDE/3.6e6
        east,north=([ra,dec]-sky[1])*[3600*np.cos(np.radians(dec)),3600]
        to_known=([ra,dec]-sky[2])*[3600*np.cos(np.radians(dec)),3600]
        positions.append(dict(epoch=yr,ra_deg=ra,dec_deg=dec,east_arcsec=east,north_arcsec=north,
                              shift_arcsec=np.hypot(east,north),known_sep_arcsec=np.linalg.norm(to_known)))
    p=pd.DataFrame(positions)
    p.to_csv(ROOT/'positions.csv',index=False,float_format='%.11g')
    print(p.round(6).to_string(index=False))

if __name__=='__main__':
    run()
