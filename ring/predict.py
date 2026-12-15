"""Freeze out-of-epoch MIPS predictions using only WISE, 2MASS and binary inputs."""
import numpy as np
import pandas as pd
from inputs import ROOT, photometry
from physical import Grains, binary, contributions, net_spectrum, LS, RS, PC, SIG, H, K, C


def bnu(w,t):
    return 2*H*C/w**3/np.expm1(H*C/(w*K*t))


def run():
    obs=photometry()
    n=32768
    b=binary(obs,n,None)
    rng=np.random.default_rng(202610)
    mag3=rng.normal(obs['mag'][1],obs['sigma'][1],n)
    stellar_scale=rng.normal(1.,.08,n)
    grey=Grains()
    base,ratios=contributions(obs,b,grey)
    templates=[('photosphere',grey,'CB',1.),('grey_edge',grey,'CB',1.),
               ('grey_outer_1.5',grey,'CB',1.5),('grey_outer_2',grey,'CB',2.),
               ('grey_at_WD_limit',grey,'WD',1.),('grey_at_M_limit',grey,'M',1.),
               ('modified_10um_beta1',Grains(10.,1.),'CB',3.),
               ('modified_2um_beta1',Grains(2.,1.),'CB',3.55),
               ('modified_2um_beta2',Grains(2.,2.),'CB',38.)]
    records=[]
    for name,g,mode,factor in templates:
        r=b[{'CB':'crit','WD':'s_wd','M':'s_m'}[mode]]*factor
        f,_,t=g.ensemble(b,r,mode)
        unit=net_spectrum(f,ratios)
        area=(10**(-.4*mag3)-base[:,1])/unit[:,1]*np.pi*RS**2
        if name=='photosphere':
            area*=0
        for wave in [23.68,71.42]:
            w=wave*1e-6
            scale=1e29/(b['d']*PC)**2
            # Infer photospheric solid angle from L and T for the M component.
            m=scale*(b['lm']*LS/(4*SIG*b['tm']**4))*bnu(w,b['tm'])*stellar_scale
            wd=scale*np.pi*(RS*b['rwd'])**2*bnu(w,b['twd'])
            dust=scale*area*np.mean(bnu(w,t),axis=1)*min(1.,(g.knee/wave)**g.beta)
            row=dict(model=name,lambda_um=wave)
            for tag,data in [('stars',m+wd),('additional',dust),('total',m+wd+dust)]:
                for p,x in zip([16,50,84],np.percentile(data,[16,50,84])):
                    row[f'{tag}_mJy_p{p}']=x
            records.append(row)
    data=pd.DataFrame(records)
    data.to_csv(ROOT/'predictions.csv',index=False,float_format='%.6g')
    print(data[['model','lambda_um','total_mJy_p16','total_mJy_p50','total_mJy_p84']].round(3).to_string(index=False))


if __name__=='__main__':
    run()
