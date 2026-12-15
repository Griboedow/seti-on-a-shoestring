"""Rank K-band CO structure and spectral similarity before reading any D6 results."""
from types import SimpleNamespace
import numpy as np
import pandas as pd
from catalogues import ABS,ROOT,TARGET,cached,mearth,table
from structure import project,sodium
from repeat import series


def shape(s,x,km_s=0.):
    good = s['snr']>4
    wave = s['wave'][good]
    keep = (wave>x[0]-.001)&(wave<x[-1]+.001)
    assert np.diff(wave[keep]).max()<.004
    z = np.log(np.interp(x/(1+km_s/299792.458),wave,s['fnu'][good]))
    return z-np.polyval(np.polyfit(x,z,2),x)


def k_order(matches):
    # Remove the fixed normalization of the original 12 km/s CO template.
    # Its scale is common to all stars, so the scale never changes their ranks.
    curve = pd.read_csv(ABS/'structure_curve.csv')
    ref = pd.read_csv(ABS/'structure.csv').query('radius_kms==12 and continuum_degree==2').iloc[0]
    template = curve.template.to_numpy()/ref.coefficient
    grid = np.arange(2.27,2.401,.00050)
    assert np.allclose(grid,curve.micron)
    x = np.arange(2.19,2.4001,.0005)
    prior = pd.read_csv(ABS/'sodium.csv').query("subset=='all' and proxy=='Na_A' and metric=='coefficient'").iloc[0]
    archive = table('newton').set_index('Name')
    rows = []
    for r in matches[matches.newton_Name.notna()].itertuples():
        src = SimpleNamespace(**archive.loc[r.newton_Name].to_dict())
        src.short = r.newton_Name.removeprefix('LSPM ')
        src.file = src.short+'_tc.fits'
        src.rv = float(src.RV)
        cached(src.file)
        s,h = mearth.spectrum(src)
        a = series(s,grid)
        if r.id==TARGET:
            target = a
            wide = shape(s,x)
        delta = 0. if r.id==TARGET else project(grid,a-target,template,2)[0]
        # With one common comparison spectrum the change in coefficient is
        # exactly the projection of the log-flux difference between stars.
        velocities = np.arange(-50,51,10)
        distance = np.array([np.sqrt(np.mean((shape(s,x,v)-wide)**2)) for v in velocities])
        best = np.argmin(distance)
        value = float(src.EWNa)
        rows.append(dict(id=r.id,name=src.short,subtype=src.SpT,exposure_date=h['utc'],
                         pointing_error_as=h['propagated_arcsec'],rv=src.rv,Na_A=value,
                         Na_check_A=sodium(s),head=mearth.head(s),change_CO=delta,
                         CO=delta+ref.coefficient,Na_proxy=prior.slope*value+prior.intercept,
                         scale_only=delta*ref.d6_dr1/ref.coefficient,
                         shape_rms=distance[best],fixed_rms=distance[5],shift_kms=velocities[best]))
    q = pd.DataFrame(rows)
    is_control = q.id!=TARGET
    for col,name,ascending in [('CO','co_rank',False),('shape_rms','shape_rank',True)]:
        q[name] = q[col].where(is_control).rank(ascending=ascending,method='min').astype('Int64')
    return q.sort_values('co_rank',na_position='first')


def h_order(matches):
    # Additional catalogue descriptions, never used to fill missing K data.
    q = matches[matches.terrien_2MASS.notna()].copy()
    z = table('terrien')
    z = z[pd.to_numeric(z.NSpT).between(4.62,5.62)&(z['2MASS']!='06052936+6049231')]
    assert len(z)==140
    use = ['NSpT','NFeH','NCO161','NCO162']
    terms = {}
    for col in use:
        t = pd.to_numeric(z[col],errors='coerce')
        scale = {'NSpT':.50,'NFeH':.12}.get(col,(t.quantile(.84)-t.quantile(.16))/2.)
        x = pd.to_numeric(q['terrien_'+col],errors='coerce')
        terms[col] = (x-x[q.id==TARGET].item())/scale
    q['H_CO'] = (terms['NCO161']+terms['NCO162'])/2.
    q['catalogue_distance'] = np.sqrt(sum(x**2 for x in terms.values())/len(terms))
    for metric,name,asc in [('H_CO','H_rank',False),('catalogue_distance','catalogue_rank',True)]:
        q[name] = q[metric].where(q.id!=TARGET).rank(ascending=asc,method='min').astype('Int64')
    return q[['id','terrien_2MASS']+['terrien_'+k for k in use]+[
        'H_CO','H_rank','catalogue_distance','catalogue_rank']].sort_values('catalogue_rank',na_position='first')


def run():
    v = pd.read_csv(ROOT/'matches.csv',dtype={'id':str})
    k,h = k_order(v),h_order(v)
    k.to_csv(ROOT/'k_rank.csv',index=False,float_format='%.10g')
    h.to_csv(ROOT/'h_rank.csv',index=False,float_format='%.10g')
    manifest = pd.DataFrame(mearth.manifest)
    manifest[manifest.url.str.endswith('.fits')].to_csv(ROOT/'spectra.csv',index=False)
    print(k[['id','name','subtype','Na_A','head','CO','scale_only','shape_rms','co_rank','shape_rank']].round(5).to_string(index=False))
    print(h.round(4).to_string(index=False))


if __name__=='__main__':
    run()
