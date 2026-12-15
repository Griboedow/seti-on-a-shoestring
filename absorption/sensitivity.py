"""Vary approximate wavelength coordinates and the coverage of empirical spectra."""
import numpy as np
import pandas as pd
from sampling import ROOT,models,raw,d6_data,control,convolve,d6_ratio,RELEASES


def run():
    a,d = d6_data()
    records = []
    for z in [-.005,-.002,-.001,0.,.001,.002,.005]:
        for mode in ['target','shared','opposing']:
            b = a.assign(wave=a.wave+z)
            q = d.assign(wave=d.wave+{'target':0.,'shared':z,'opposing':-z}[mode])
            ref = control.spectrum(q,6)(b.wave)
            row = dict(offset_nm=1000*z,assignment=mode)
            for rel in RELEASES:
                row['d6_'+rel] = d6_ratio(b,b.mJy/ref,rel)[0]
            records.append(row)
    tab = pd.DataFrame(records)
    tab.to_csv(ROOT/'wavelength.csv',index=False,float_format='%.9g')
    print(tab[['d6_dr1','d6_qr3']].agg(['min','max']))
    rows = []
    for m in models().query("family=='IRTF'").itertuples():
        s = raw(m.name)
        for snr in [2.,4.,8.]:
            y,w = convolve(s,a,quality=snr)
            for coverage in [.70,.80,.90]:
                ok = w>=coverage
                for rel in RELEASES:
                    metric,n1,n2 = d6_ratio(a,np.where(ok,y/a.reference,np.nan),rel)
                    star = d6_ratio(a,np.where(ok,a.mJy/a.reference,np.nan),rel)[0]
                    rows.append(dict(name=m.name,subtype=m.subtype,snr=snr,coverage=coverage,release=rel,
                                     mid=n1,red=n2,d6=metric,observed=star,residual=star-metric))
    e = pd.DataFrame(rows)
    e.to_csv(ROOT/'irtf.csv',index=False,float_format='%.9g')
    print(e.groupby(['release','snr','coverage']).residual.agg(['min','median','count']).round(4))


if __name__=='__main__':
    run()
