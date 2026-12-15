"""Vary the control photosphere, sampling, rotation phase, spots and added continua."""
import sys
import numpy as np
import pandas as pd
from astropy.constants import c,h,k_B,G,M_sun,pc
from sampling import (ROOT,ID,models,raw,fid,d3_metadata,d6_data,convolve,
                      synthetic_reference,d3_ratio,d6_ratio,RELEASES,FAMILIES,control)
sys.path.insert(0,str(ROOT.parent/'phase'))
from orbit import bjds,phase


def planck(w,t):
    a = w*1.e-6
    return 2*h.value*c.value/a**3/np.expm1(h.value*c.value/(a*k_B.value*t))


def wd(w,mass,t,logg):
    rad2 = (G.value*M_sun.value*mass)/(10**logg/100.)
    return 1.e29*np.pi*rad2/(16.28*pc.value)**2*planck(w,t)


def compare():
    a,d = d6_data()
    b = d3_metadata()
    five = control.data()
    five = control.within(five[(five.id==ID)&five.accepted],5).reset_index(drop=True)
    m = models()
    locked = pd.read_csv(ROOT/'locked.csv')
    grid = m[(m.logg==5)&m.temperature.between(3000,3500)]
    rows = []

    def record(test,name,ref,variant,contrast,f3=None,broad=None):
        row = dict(test=test,name=name,reference=ref,variant=variant)
        for rel in RELEASES:
            row['d6_'+rel] = d6_ratio(a,contrast,rel)[0]
            row['d3_'+rel] = d3_ratio(b,f3,rel)[0] if f3 is not None else np.nan
            row['colour_'+rel] = (np.median(np.asarray(contrast)[a.release==rel])
                    /np.median(np.asarray(broad)[five.release==rel])-1 if broad is not None else np.nan)
        rows.append(row)

    for family in FAMILIES:
        base = fid(family)
        g = grid[grid.family==family]
        # Change the atmosphere shared by the synthetic comparison sample.
        vals = {r.name:convolve(raw(r.name),a)[0] for r in g.itertuples()}
        vals5 = {r.name:convolve(raw(r.name),five)[0] for r in g.itertuples()}
        for ref in g.name:
            center = synthetic_reference(d,raw(ref),a)
            for name in g.name:
                # The broad colour uses the same unsmoothed model for D5 and D6.
                record('pair',name,ref,family,vals[name]/center)
                for rel in RELEASES:
                    c6 = np.median((vals[name]/vals[ref])[a.release==rel])
                    c5 = np.median((vals5[name]/vals5[ref])[five.release==rel])
                    rows[-1]['colour_'+rel] = c6/c5-1

        # For spot mixtures, projected coverage preserves bolometric Teff
        # under an isotropic two-temperature approximation.
        center = synthetic_reference(d,raw(base),a)
        for hot in [3300,3400,3500,3600]:
            warm = raw(fid(family,hot))
            for cool in [2600,2800,3000,3100]:
                cold = raw(fid(family,cool))
                assert np.array_equal(warm['wave'],cold['wave'])
                frac = (hot**4-3220**4)/(hot**4-cool**4)
                combo = dict(wave=warm['wave'],fnu=frac*cold['fnu']+(1-frac)*warm['fnu'])
                record('spots',f'{family}_{hot}_{cool}',base,f'{frac:.5f}',
                        convolve(combo,a)[0]/center,convolve(combo,b)[0])

        subset = sorted(set(locked[locked.family==family].name)|set(g.name))
        p = phase(bjds(a.mjd.to_numpy()))
        # Both orbital signs and quadratures, plus fixed +/-180 km/s.
        velocity = {f'offset_{i}':i for i in [-180,180]}
        velocity.update({f'sine_{s}':125.33*np.sin(2*np.pi*(p+s)) for s in [0,.25,.5,.75]})
        for kind in ['gaussian','broad','narrow','box']:
            if kind=='box':
                # With a top hat two discrete edge samples can change the
                # covered area by about 1% at the resolution of the BT grid.
                v = d.copy()
                v['mJy'],fraction = convolve(raw(base),d,kind)
                assert fraction.min()>.975
                ref = control.spectrum(v,6)(a.wave)
            else:
                ref = synthetic_reference(d,raw(base),a,kind)
            for name in subset:
                model = raw(name)
                record('passband',name,base,kind,convolve(model,a,kind)[0]/ref,convolve(model,b,kind)[0])
                if kind=='gaussian':
                    for label,v in velocity.items():
                        record('velocity',name,base,label,convolve(model,a,velocity=v)[0]/ref)

    v5 = control.pool(control.data(),5)
    star5 = control.spectrum(v5,5)(five.wave)
    star6 = a.reference.to_numpy()
    wave5,wave6 = five.wave.to_numpy(),a.wave.to_numpy()
    record('measured','LHS1817','controls','primary',a.mJy/star6,broad=five.mJy/star5)
    record('smooth','grey_ring','controls','WISE',1.+control.addition(wave6)/star6,
           broad=1.+control.addition(wave5)/star5)
    for mass,t,g in [(.5,6200,7.87),(.6,6300,8.),(1.11,7200,8.8)]:
        record('smooth','WD','controls',f'{mass}_{t}_{g}',1.+wd(wave6,mass,t,g)/star6,
               broad=1.+wd(wave5,mass,t,g)/star5)
    # Force a smooth emitter to reproduce the D6 split. What else does it require?
    obs = np.mean([d6_ratio(a,a.mJy/star6,r)[0] for r in RELEASES])
    for t in [180,250,350,450,600,900,1200]:
        r6 = planck(wave6,t)/star6
        mid,red = [np.median(r6[s]) for s in [wave6<=4.8,wave6>4.8]]
        if red<=(1+obs)*mid:
            continue
        scale = obs/(red-(1+obs)*mid)
        record('smooth','blackbody','controls',str(t),1.+scale*r6,
               broad=1.+scale*planck(wave5,t)/star5)
        rows[-1]['relative_added_D6'] = np.median(scale*r6)
        rows[-1]['added_12um_mJy'] = scale*planck(12.,t)
    out = pd.DataFrame(rows)
    out.to_csv(ROOT/'stress.csv',index=False,float_format='%.9g')
    p = out[out.test=='pair'].copy()
    print(p.loc[p.groupby('variant').d6_dr1.idxmax()].round(5).to_string(index=False))
    print(out.groupby('test')[['d6_dr1','d6_qr3']].agg(['min','max']).round(5))
    print(out[out.test.isin(['smooth','measured'])].round(5).to_string(index=False))


if __name__=='__main__':
    compare()
