"""Pair detectors, report the scan sampling and test relative astrometry."""
import numpy as np
import pandas as pd
from spx_score import control, scatter, ID, ROOT
from irtf import WINDOW


def read(name):
    try:
        return pd.read_csv(ROOT/(name+'.csv'),dtype={'id':str})
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def pair(q,keys):
    return q[q.det==5].merge(q[q.det==6],on=keys,suffixes=('_5','_6'),validate='one_to_one')


def colours():
    rows = []
    for label,prefix in [('free',''),('forced','forced_')]:
        s = read(prefix+'tested')
        loo = pair(read(prefix+'loo'), ['id'])
        lhs = loo.ratio_6/loo.ratio_5
        if s.empty:
            continue
        for r in pair(s,['release','temp']).itertuples():
            obs = r.observed_ratio_6/r.observed_ratio_5
            inj = loo['injected_'+str(r.temp)+'_6']/loo['injected_'+str(r.temp)+'_5']
            rows.append(dict(method=label,release=r.release,temp=r.temp,observed=obs,
                      prediction=r.ratio_6/r.ratio_5,controls=len(loo),scatter=scatter(lhs.to_numpy()),
                      high_rank=1+int((lhs>=obs).sum()), injected_le=int((inj<=obs).sum())))
    table = pd.DataFrame(rows)
    table.to_csv(ROOT/'spx_ratios.csv',index=False,float_format='%.9g')
    print(table[table.temp==1000].round(5).to_string(index=False))


def statistics():
    data = read('photometry')
    forced = read('forced')
    signed = read('forced_spectra')
    free = read('spectra')
    rows = []
    for (det,release),g in data.groupby(['det','release']):
        t = control.within(g,det).sort_values('mjd')
        if t.empty:
            continue
        season = (t.mjd.diff()>30).cumsum()
        groups = [('all',t),*[(str(season_id),j) for season_id,j in t.groupby(season)]]
        for label,q in groups:
            f = forced[forced.key.isin(q.key) & forced.accepted]
            row = dict(det=det,release=release,season=label,first=q.mjd.min(),last=q.mjd.max(),
                    visits=len(q),median_snr=q.snr.median(),free_n=int(q.accepted.sum()),
                    forced_n=len(f),median_mask_weight=q.retained.median(),
                    usable_A=int(q.a_accepted.sum()),both=int((q.a_accepted & q.accepted).sum()))
            for name,frame in [('free',free),('forced',signed)]:
                if frame.empty:
                    continue
                p = frame[frame.key.isin(q.key)]
                if len(p)>=control.MINIMUM:
                    row[name+'_ratio'] = p.ratio.median()
                    row[name+'_scatter'] = scatter(p.ratio.to_numpy())
            agreed = f[f.free_ok]
            if len(agreed):
                row['median_signed_to_free'] = (agreed.flux/agreed.free_flux).median()
            rows.append(row)
    pd.DataFrame(rows).to_csv(ROOT/'visits.csv',index=False,float_format='%.9g')
    print(pd.DataFrame(rows).round(4).to_string(index=False))


def spatial():
    data = read('photometry').set_index('key')
    inj = read('injected')
    rows = []
    if inj.empty:
        return
    for (det,rel,temp,pos),s in inj.groupby(['det','release','temp','position']):
        for tag,g in [('primary',s[s.accepted]),('relaxed',s)]:
            t = control.within(g,det)
            a = t[t.anchored]
            row = dict(release=rel,det=det,temp=temp,position=pos,version=tag,n=len(t),anchored=len(a))
            if len(t)>=control.MINIMUM:
                row.update(recovered=t.recovered.median(),frac_below_80=(t.recovered<.8).mean())
            if len(a)>=control.MINIMUM:
                d = data.loc[a.key]
                dx,dy = d.dE.to_numpy(),d.dN.to_numpy()
                row.update(east=dx.mean(),north=dy.mean(),med_east=np.median(dx),med_north=np.median(dy),
                     scatter_east=scatter(dx),scatter_north=scatter(dy),shift_east=a.east.median(),
                     shift_north=a.north.median(),linear_east=a.linear_east.median(),linear_north=a.linear_north.median())
            rows.append(row)
    q = pd.DataFrame(rows)
    q.to_csv(ROOT/'spx_location.csv',index=False,float_format='%.9g')
    print(q[(q.temp==1000)&(q.det==6)].round(4).to_string(index=False))


def compare_windows():
    # Compare medians on the same sampling grid, allowing only short interpolation
    # spans. A common wavelength interval avoids strong gaps in the SpeX spectra.
    from spx_score import SCR
    spex = pd.read_csv(SCR/'irtf_shapes.csv')
    q = read('forced_spectra')
    rows = []
    for rel,g in q.groupby('release'):
        for name,group in spex.groupby('file'):
            row = dict(release=rel,file=name)
            for det,(low,high) in WINDOW.items():
                f = g[(g.det==det)&g.wave.between(low,high)]
                s = group[group.det==det]
                if s.empty:
                    continue
                z = np.interp(f.wave,s.micron,s.scaled_mJy)
                ok = np.isfinite(z)
                row['n_'+str(det)] = int(ok.sum())
                if ok.sum()>=4:
                    row['ratio_'+str(det)] = np.median(f.measured.to_numpy()[ok]/z[ok])
                    row['ref_'+str(det)] = np.median(f.photosphere.to_numpy()[ok]/z[ok])
            if 'ratio_5' in row and 'ratio_6' in row:
                row['colour'] = row['ratio_6']/row['ratio_5']
                row['ref_colour'] = row['ref_6']/row['ref_5']
            rows.append(row)
    f = pd.DataFrame(rows)
    f.to_csv(ROOT/'irtf_windows.csv',index=False,float_format='%.9g')
    print(f.groupby('release').median(numeric_only=True).round(4))


def red_edge():
    # External diagnostic chosen from the LHS 1817 analysis. Use its original
    # 20-star baseline so that a constant colour normalization cancels out.
    ref = control.spectrum(control.pool(control.data(),6),6,.045)
    rows = []
    for mode,name in [('free','photometry'),('signed','forced')]:
        h = read(name)
        h = control.within(h[(h.id==ID)&h.accepted],6)
        for release,t in h.groupby('release'):
            t = t.sort_values('mjd')
            season = (t.mjd.diff()>=30).cumsum()
            groups = [('all',t),*[(str(season_id),j) for season_id,j in t.groupby(season)]]
            for label,q in groups:
                hi = q.wave>4.8
                good = bool(hi.sum()>=3 and (~hi).sum()>=3 and len(q)>=7)
                row = dict(method=mode,release=release,season=label,first=q.mjd.min(),last=q.mjd.max(),
                           nmid=int((~hi).sum()),nred=int(hi.sum()),eligible=good)
                if good:
                    ratio = q.flux/ref(q.wave)
                    plain = q.flux*q.wave**2
                    row.update(contrast=ratio[hi].median()/ratio[~hi].median()-1.,
                               plain=plain[hi].median()/plain[~hi].median()-1.)
                rows.append(row)
    d = pd.DataFrame(rows)
    d.to_csv(ROOT/'external_edge.csv',index=False,float_format='%.10g')
    print(d.round(5).to_string(index=False))


if __name__ == '__main__':
    colours()
    statistics()
    spatial()
    compare_windows()
    red_edge()
