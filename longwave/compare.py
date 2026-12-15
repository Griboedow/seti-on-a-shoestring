"""Compare the fixed observation to the two primary prospective predictions."""
import json
import sys
import numpy as np
import pandas as pd
from astropy.constants import c,h,k_B
from retrieve import ROOT

sys.path.insert(0,str(ROOT.parent/'ring'))
from inputs import responses

def corr(w,t):
    # MIPS Handbook Table 4.16. Interpolate in log temperature for smooth spectra.
    temp=[300.,500.,1000.,5000.,10000.]
    factors={24:[.970,.983,.992,.999,1.000],70:[.980,.989,.995,.999,1.000]}
    return np.interp(np.log(t),np.log(temp),factors[w])

def w4(stretch):
    # Independent calibration check using the earlier empirical W4 estimate.
    q=json.loads((ROOT.parent/'shortwave'/'hosts'/'lhs_summary.json').read_text())
    wave,resp=list(responses(stretch))[-1]
    def convert(t,vega):
        B=2*h.value*c.value**2/wave**5/np.expm1(h.value*c.value/(wave*k_B.value*t))
        solid_angle=vega/np.trapezoid(B*resp,wave)
        w=23.675e-6
        bnu=2*h.value*c.value/w**3/np.expm1(h.value*c.value/(w*k_B.value*t))
        return solid_angle*bnu*1e29*corr(24,t)
    m=10**(-.4*q['expected'][2])
    total=10**(-.4*q['observed'][2])
    star=convert(3220.,m)
    extra=convert(582.,total-m)
    return dict(w4_stretch=stretch,photosphere=star,extra=extra,steady=star+extra)

def run():
    m=json.loads((ROOT/'measurement.json').read_text())
    prediction=pd.read_csv(ROOT.parent/'ring'/'predictions.csv')
    primary=prediction[prediction.model.isin(['grey_edge','photosphere'])]
    results=[]
    for row in primary.itertuples():
        band=24 if row.lambda_um<30 else 70
        data=m[next(key for key in m if ('M1' if band==24 else 'mfilt') in key)]
        # Scale the frozen total quantiles by one effective colour factor.
        # This preserves the predicted total median, including correlations.
        cs,cd=corr(band,3220.),corr(band,582.)
        w=row.additional_mJy_p50/(row.stars_mJy_p50+row.additional_mJy_p50)
        factor=(1-w)*cs+w*cd
        predicted=row.total_mJy_p50*factor
        scale=.5*(row.total_mJy_p84-row.total_mJy_p16)*factor
        measured,err=data['flux_mJy'],data['scale_mJy']
        results.append(dict(model=row.model,band=band,mono_mJy=row.total_mJy_p50,
            K_star=cs,K_warm=cd,K_effective=factor,nominal_mJy=predicted,
            prediction_scale=scale,measured_mJy=measured,measurement_scale=err,
            residual_mJy=measured-predicted,scaled_residual=(measured-predicted)/np.hypot(scale,err)))
    p=pd.DataFrame(results)
    p.to_csv(ROOT/'comparison.csv',index=False,float_format='%.9g')
    print(p.round(4).to_string(index=False))
    k=pd.DataFrame([w4(s) for s in [1.,1.033]])
    k.to_csv(ROOT/'w4_translation.csv',index=False,float_format='%.9g')
    print(k.round(4).to_string(index=False))

if __name__=='__main__':
    run()
