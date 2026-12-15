"""Numerical, energy, wavelength and orbital-phase cross-checks for the WISE fits."""
import json
import numpy as np
import pandas as pd

from inputs import ROOT, photometry
from physical import AU, RS, LS, PC, SIG, TUNIT, STABILITY, Grains, binary, contributions, net_spectrum
from inference import mag, flux, percentiles, plain, likelihood, draws
from predict import bnu


def crosscheck():
    x=json.loads((ROOT/'summary.json').read_text())
    obs=photometry()
    g=Grains()
    b=binary(obs,8192,None)
    base,ratios=contributions(obs,b,g)
    signal=g.spectrum(b['tm']) * (
        b['lm']*LS/(4*np.pi*SIG*RS**2*b['tm']**4*b['d']**2))[:,None]
    wd=g.spectrum(b['twd'])*(b['rwd']/b['d'])[:,None]**2
    checks={'star_planck_control_delta_mag':dict(zip(['W2','W3','W4'],[
        percentiles(a) for a in (mag(signal[:,1:]+wd[:,1:])-mag(base)).T]))}
    checks['WD_light_percent']=dict(zip(['W2','W3','W4'],[
        percentiles(a) for a in (100*wd[:,1:]/base).T]))
    # Deliberately poor alternative to the empirical template. Test its Ks
    # prediction before interpreting the change of colour temperature.
    central=binary(obs,1,.64)
    m0=g.spectrum(central['tm'])*(central['lm']*LS/(
        4*np.pi*SIG*RS**2*central['tm']**4*central['d']**2))[:,None]
    w0=g.spectrum(central['twd'])*(central['rwd']/central['d'])[:,None]**2
    excess=flux(obs['mag'])-(m0+w0)[0,1:]
    tt=np.geomspace(80,2600,1000)
    sed=g.spectrum(tt)
    color=mag(sed[:,2]/sed[:,3])
    fit_temp=np.interp(mag(excess[1]/excess[2]),color[::-1],tt[::-1])
    checks['smooth_star_stress']=dict(K_W234=mag(m0+w0)[0],temperature=fit_temp,
        point_radius_au=((TUNIT/fit_temp)**2*np.sqrt(central['lm']+central['lwd']))[0])
    # A sensitivity case using the pre-HST M-star estimates in Winters et al.
    older_mass=.29
    older_mu=older_mass/(b['wd']+older_mass)
    older_a=b['sep']*((b['wd']+older_mass)/(b['wd']+b['m']))**(1/3)
    older_lum=4*np.pi*SIG*(RS*.293)**2*3270.**4/LS
    checks['older_M_parameters']=dict(luminosity=older_lum,
        critical_radius=percentiles(older_a*STABILITY((older_mu,b['e']))),
        point_radius_ratio=percentiles(np.sqrt((older_lum+b['lwd'])/(b['lm']+b['lwd']))))
    # With uniform azimuth and a circular binary the flux is invariant to rotation.
    # An eccentric binary adds a small signal even when the dust is axisymmetric.
    r=b['crit']
    f,l,t=g.ensemble(b,r)
    expected_light=(b['lm']/(r*r-b['am']**2)+b['lwd']/(r*r-b['aw']**2))*(RS/AU)**2/4
    checks['max_relative_phase_integral_error']=float(np.max(abs(l/expected_light-1)))
    assert checks['max_relative_phase_integral_error']<1e-8
    area=(flux(obs['mag'][1])-base[:,1])/net_spectrum(f,ratios)[:,1]
    dmag=[]
    for sign in [-1,1]:
        trial=dict(b)
        for k in ['sep','am','aw']:
            trial[k]=b[k]*(1+sign*b['e'])
        u=g.ensemble(trial,r)[0]
        # Hold the same physical star and dust area at both binary phases.
        dmag.append(mag(base+area[:,None]*(u[:,1:]-f[:,0,None]*ratios)))
    checks['apastron_minus_periastron_mmag']=dict(zip(['W2','W3','W4'],[
        percentiles(a) for a in ((dmag[1]-dmag[0])*1000).T]))
    checks['ten_micron_mass_kg']=percentiles(4/3*3000*1e-5*area*np.pi*RS**2)
    checks['absorbing_fraction_if_opaque_H_over_r']=percentiles(l*area/(b['lm']+b['lwd']))
    # Flat, uniformly bright stellar discs subtend a finite angle near the M star.
    # The simple dilution approximation underestimates heating there.
    rm=np.sqrt(b['lm']*LS/(4*np.pi*SIG*b['tm']**4))/AU
    checks['R_M_over_S_limit']=percentiles(rm/b['s_m'])
    checks['min_T_M_finite_disc']=percentiles(
        TUNIT*(b['lm']/b['s_m']**2*2/(1+np.sqrt(np.maximum(0,1-(rm/b['s_m'])**2))))**.25)
    checks['W3_control_error']=float(obs['sigma'][1])
    checks['direct_comparison']={}
    d=pd.read_csv(ROOT/'dynamics.csv')
    for key,rows in d.groupby(['steps','wd_mass']):
        steps,wdm=key
        first=rows.loc[rows.survive_2000==rows.n,'radius_over_binary'].min()
        end=rows.loc[rows.survive_2000<rows.n,'radius_over_binary'].max()
        source=x['endpoints'][str(wdm)]
        ratio=source['crit']/source['sep']
        checks['direct_comparison'][str(steps)+'_'+str(wdm)]=dict(
            first_all=first,last_loss=end,q18=ratio,difference=first-ratio)
        assert abs(first-ratio)<.035
    # Compare independently seeded and larger integrations of orbital uncertainty.
    trial=binary(obs,3072,None,seed=955)
    values=likelihood(obs,trial,g,g,q=[.75,1,1.5,2])
    z=x['radius_models']['grey']['all']
    dev=max(abs(values.logL_all.iloc[i]-z['logL_max']-np.log(z[f'relL_q{q:g}']))
            for i,q in enumerate([.75,1.,1.5,2.]) if i)
    checks['max_change_logL_second_seed']=dev
    assert dev<.04
    prediction=pd.read_csv(ROOT/'predictions.csv')
    old=prediction[prediction.model=='grey_edge'].total_mJy_p50.values
    assert np.allclose(old,[10.761,1.417],atol=.001)
    # Check that the signed prediction residuals include zero for both test bands.
    for field in ['delta_W2','delta_W4']:
        s=x['W3_predictions']['grey'][field]
        assert s[0]<0<s[2]
    # Compare the grey colour against the earlier independent coarse-grid fit.
    previous=json.loads((ROOT.parent/'shortwave'/'hosts'/'lhs_summary.json').read_text())
    assert abs(x['W34_only']['grey_point_T'][1]-previous['two_band_T_K'])<10
    assert np.allclose(obs['expected'],previous['expected'])
    wave_grid=[3.5,4.0,4.5,5.,5.6,7.7,10.,12.8,15.,18.,21.,25.5,34.,50.,100.]
    spectra=[]
    m=obs['mag']+draws(obs,len(b['m']))
    for name,obj,factor,mode in [('grey',g,1.,'CB'),('outer_grey',g,2.,'CB'),
                ('WD',g,1.,'WD'),('knee10',Grains(10.,1.),3.,'CB'),
                ('knee2',Grains(2.,1.),3.55,'CB'),('knee2_beta2',Grains(2.,2.),38.,'CB')]:
        f,l,t=obj.ensemble(b,(b['crit'] if mode=='CB' else b['s_wd'])*factor,mode)
        area=(flux(m[:,1])-base[:,1])/net_spectrum(f,ratios)[:,1]
        for w in wave_grid:
            v=(area*np.pi*(RS/(b['d']*PC))**2*1e29*np.mean(bnu(w*1e-6,t),axis=1)
               *min(1.,(obj.knee/w)**obj.beta))
            spectra.append([name,w,*percentiles(v)])
    pd.DataFrame(spectra,columns=['model','micron','excess_mJy_p16','excess_mJy_p50',
                  'excess_mJy_p84']).to_csv(ROOT/'spectra.csv',index=False,float_format='%.7g')
    (ROOT/'checks.json').write_text(json.dumps(checks,indent=2,default=plain,allow_nan=False)+'\n')
    print(json.dumps(checks,indent=2,default=plain))


if __name__=='__main__':
    crosscheck()
