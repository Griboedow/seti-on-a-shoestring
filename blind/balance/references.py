"""Restrict a large cone request to objects on the target's detector."""
import hashlib
from concurrent.futures import ThreadPoolExecutor
from measure import ROOT, SCR, requests, pd, np, blocks
from download import API

TAP = 'https://irsa.ipac.caltech.edu/TAP/sync'
QUERY = ("SELECT oid,ra,dec,nobs,medianmag FROM ztf_objects_dr24 "
         "WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',278.92189653,64.54177038,0.025))")
IDS = [827116300001851, 827216300003682]


def cached(name, url, params):
    path = SCR/name
    if not path.exists():
        r = requests.get(url, params=params, timeout=160)
        r.raise_for_status()
        assert b'oid' in r.content[:150]
        path.write_bytes(r.content)
    return pd.read_csv(path)


def objects(wide=False):
    query = QUERY.replace("0.025)", "0.13333333)") if wide else QUERY
    a = cached("outer.csv" if wide else "ztf_objects.csv", TAP, dict(QUERY=query, REQUEST='doQuery', FORMAT='csv', LANG='ADQL'))
    # ZTF OIDs contain field, filter, CCD and quadrant. The 8-digit tail is a source.
    prefixes = [v//100_000_000 for v in IDS]
    z = a[(a.oid//100_000_000).isin(prefixes) & (a.nobs>=24)
          & a.medianmag.between(13, 19.5)].sort_values('oid')
    assert set(IDS) <= set(z.oid)
    print(len(a),len(z),flush=True)
    return z


def fetch(oid):
    return cached(f'oid{oid}.csv', API, dict(ID=str(oid), TIME='58484 60530', FORMAT='csv'))



def select():
    near = objects()
    more = objects(True)
    more['sep'] = 3600*np.hypot((more.ra-278.92189653)*np.cos(np.deg2rad(64.54177038)),
                              more.dec-64.54177038)
    chosen = []
    for oid in IDS:
        mag = near.loc[near.oid == oid, 'medianmag'].item()
        same = more.oid//100_000_000 == oid//100_000_000
        mask = same & (more.nobs >= 100) & (more.sep > 90) & ((more.medianmag-mag).abs() <= 1.5)
        chosen.extend(more[mask].nsmallest(10,'sep').oid)
    return list(near.oid)+chosen



def offsets(g):
    band = g.filtercode.iloc[0][1]
    oid = g.oid.iloc[0]
    assert g.oid.nunique() == 1
    d = g[(g.catflags == 0) & (g.magerr > 0) & (g.magerr <= .10) & g.mag.between(13,20.5)]
    a = d.groupby(np.floor(d.mjd))[['mag','magerr','mjd']].median()
    v = blocks(band, oid, a.mag, a.magerr, a.mjd)
    x, y = 278.92189653, 64.54177038
    sep = 3600*np.hypot((d.ra.median()-x)*np.cos(np.deg2rad(y)), d.dec.median()-y)
    use = min(v[band+'_n0'],v[band+'_n2']) >= 12
    return dict(oid=oid, band=band, field=g.field.iloc[0], arcsec=sep,
                median=a.mag.median(), n0=v[band+'_n0'], n2=v[band+'_n2'],
                delta_mag=v[band+'2']-v[band+'0'], enough=use)


def control():
    ids = select()
    with ThreadPoolExecutor(3) as pool:
        out = list(pool.map(fetch, ids))
    target = pd.read_csv(SCR/'C40.csv')
    data = [offsets(d) for d in out]
    for oid, v in target[(target.field == 826) & target.filtercode.isin(['zg','zr'])].groupby('oid'):
        data.append(offsets(v))
    result = pd.DataFrame(data)
    for band, oid in zip('gr',IDS):
        mask = result.band == band
        base = result.loc[result.oid==oid,'median'].item()
        result.loc[mask,'near_mag'] = (result.loc[mask,'median']-base).abs() <= 1.5
    result['used'] = result.enough & result.near_mag & (result.arcsec>5)
    result.to_csv(ROOT/'control.csv',index=False,float_format='%.11g')
    print(result.loc[result.arcsec<5].round(5).to_string(index=False))
    print(result[result.used].groupby(['band',result.arcsec<=90]).delta_mag.agg(['size','median']))
    paths = [SCR/s for s in ('ztf_objects.csv','outer.csv')]+[SCR/f'oid{i}.csv' for i in ids]
    (ROOT/'control.sha256').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n' for p in paths))


def yearly():
    raw = pd.read_csv(SCR/'C40.csv')
    irm = pd.read_csv(ROOT.parents[1] / 'switching/late_visits.csv')
    q = irm[(irm.field=='C40') & (irm.slot==0)]
    rows = []
    for oid, band in zip(IDS,'gr'):
        d = raw[(raw.oid==oid)&(raw.catflags==0)&(raw.magerr>0)&(raw.magerr<=.1)&raw.mag.between(13,20.5)]
        nights = d.groupby(np.floor(d.mjd)).mag.median()
        for year, v in nights.groupby(pd.to_datetime(nights.index-40587,unit='D').year):
            rows.append(dict(band=band,year=year,n=len(v),median=v.median()))
    for j in ('1','2'):
        for year,v in q.groupby(pd.to_datetime(q.mjd-40587,unit='D').dt.year):
            rows.append(dict(band='W'+j,year=year,n=len(v),median=v['f'+j].median(),
                             raw=(v['f'+j]*v['correction'+j]).median()))
        y = q['f'+j]*q['correction'+j]
        print('Raw gain mJy',j,y[q.mjd>=59945].median()-y[q.mjd<59215].median())
    pd.DataFrame(rows).to_csv(ROOT/'annual.csv',index=False,float_format='%.11g')


if __name__ == '__main__':
    control()
    yearly()
