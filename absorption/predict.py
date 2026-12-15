"""Predict the D3 ratio without reading D3 fluxes."""
import numpy as np
import pandas as pd
from sampling import (ROOT,ID,models,raw,fid,d3_metadata,d6_data,convolve,
                      synthetic_reference,d3_ratio,d6_ratio,RELEASES,FAMILIES)


def run():
    a,d = d6_data()
    b = d3_metadata()
    expected = pd.read_csv(ROOT.parent/'colour'/'edge.csv',dtype={'id':str})
    expected = expected[(expected.id==ID)&(expected.width==.045)].set_index('epoch')
    for rel in RELEASES:
        assert np.isclose(d6_ratio(a,a.mJy/a.reference,rel)[0],expected.loc[rel,'contrast'],atol=1.e-10)
    reference = {family:synthetic_reference(d,raw(fid(family)),a) for family in FAMILIES}
    records = []
    for r in models().itertuples():
        s = raw(r.name)
        m6,w6 = convolve(s,a)
        m3,w3 = convolve(s,b)
        emp = r.family=='IRTF'
        if not emp:
            assert w6.min()>.995 and w3.min()>.995
        m6[w6<.8] = np.nan
        m3[w3<.8] = np.nan
        for rel in RELEASES:
            absolute,n1,n2 = d6_ratio(a,m6/a.reference,rel)
            matched = d6_ratio(a,np.where(np.isfinite(m6),a.mJy/a.reference,np.nan),rel)[0]
            alt = d6_ratio(a,m6/reference[r.family],rel)[0] if not emp else np.nan
            k,k1,k2 = d3_ratio(b,m3,rel)
            records.append(dict(name=r.name,family=r.family,release=rel,temperature=r.temperature,
                                metal=r.metal,logg=r.logg,mid=n1,red=n2,d6_empirical=absolute,
                                d6_synthetic=alt,observed_subset=matched,blue3=k1,red3=k2,d3=k))
    out = pd.DataFrame(records)
    out.to_csv(ROOT/'predictions.csv',index=False,float_format='%.10g')
    rows = []
    for family in FAMILIES:
        z = out[(out.family==family)&(out.logg==5.)&out.temperature.between(3000,3500)].copy()
        z['error2'] = (z.d6_synthetic-z.observed_subset)**2
        v = z.groupby('name').error2.mean()
        for kind,name in [('nominal',fid(family)),('nearest',v.idxmin())]:
            t = z[z.name==name].set_index('release')
            row = dict(family=family,choice=kind,name=name,rms=np.sqrt(v[name]))
            for rel in RELEASES:
                row['d6_'+rel] = t.loc[rel,'d6_synthetic']
                row['d3_'+rel] = t.loc[rel,'d3']
            rows.append(row)
    ans = pd.DataFrame(rows)
    ans.to_csv(ROOT/'locked.csv',index=False,float_format='%.10g')
    print(ans.round(6).to_string(index=False))
    print(out.groupby(['family','release'])[['d6_empirical','d6_synthetic','d3']].agg(['min','max','count']).round(4))


if __name__=='__main__':
    run()
