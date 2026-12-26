"""Smooth orbital profiles and drift checks at fixed, independently calibrated clocks."""
import numpy as np
import pandas as pd
from search import ROOT, BINS, read


def offset(t, y, w, p, anchor, half):
    index = np.floor(((t-anchor)/p % 1)*BINS).astype(int) % BINS
    k = int(round(2*half*BINS))
    v = np.bincount(index, w, minlength=BINS)
    a = np.bincount(index, w*y, minlength=BINS)
    start = np.arange(BINS)
    stop = start+k
    ww, yy = [np.r_[0., np.tile(x, 2).cumsum()] for x in (v, a)]
    u = ww[stop]-ww[start]
    z = yy[stop]-yy[start]
    with np.errstate(divide='ignore', invalid='ignore'):
        score = ((a.sum()-z)/(v.sum()-u) - z/u)/np.sqrt(1/u+1/(v.sum()-u))
    picked = np.nanargmax(score)
    return ((picked/BINS+half+.5) % 1-.5)/half


def profile(phase, width, rate, w, block):
    ok = abs(phase)+width <= .75
    x, h, y, w, group = [k[ok] for k in (phase, width, rate, w, block)]
    box = np.clip((np.minimum(x+h, .18)-np.maximum(x-h, -.18))/(2*h), 0., 1.)
    design = np.array([np.ones_like(x), x, x**2+h**2/3, box]).T
    gram = design.T @ (design*w[:, None])
    rhs = design.T @ (y*w)
    full = np.linalg.solve(gram, rhs)
    loo = []
    for k in np.unique(group):
        m = group == k
        matrix = gram-design[m].T @ (design[m]*w[m, None])
        vector = rhs-design[m].T @ (y[m]*w[m])
        loo.append(np.linalg.solve(matrix, vector))
    se = np.sqrt(len(loo)-1)*np.std(loo, axis=0)
    return dict(observations=len(x), blocks=len(loo), slope=full[1], quadratic=full[2],
                bump=full[3], error=se[3], z=full[3]/se[3])


def diagnostic(band, row, clk, path):
    t, dt, y, err = read(row, path, band == 'asm')
    cal = np.floor((t-50000)/row.period).astype(int) % 2 == 0
    med = np.median(y[cal])
    s = 1.4826*np.median(abs(y[cal]-med))
    w = 1/np.maximum(np.median(err[cal]), err)**2
    y = np.clip(y, med-6*s, med+6*s)
    earlier = t < np.median(t[cal])
    drift = [offset(t[m], y[m], w[m], clk.p, clk.t0, clk.half) for m in (cal & earlier, cal & ~earlier)]
    cycles = (t-clk.t0)/clk.p
    orbit = np.rint(cycles).astype(int)
    phase = (cycles-orbit)/clk.half
    width = dt/(2*clk.p*clk.half)
    check = profile(phase[~cal], width[~cal], y[~cal], w[~cal], orbit[~cal]//20)
    return dict(band=band, name=row.name, n=len(y), n_cal=int(cal.sum()), n_test=int((~cal).sum()),
                start=min(t), stop=max(t), window_hours=24*clk.p*clk.half*.36,
                offset_first=drift[0], offset_last=drift[1], **check)


def run():
    rows = []
    data = {}
    for band in ['bat', 'asm']:
        paths = pd.read_csv(ROOT/f'{band}_files.csv').set_index('name').local
        clocks = pd.read_csv(ROOT/f'{band}_clocks.csv').set_index('name')
        for r in pd.read_csv(ROOT/'targets.csv').itertuples():
            rows.append(diagnostic(band, r, clocks.loc[r.name], paths[r.name]))
        data[band] = pd.read_csv(ROOT/f'{band}.csv')
    df = pd.DataFrame(rows)
    df.to_csv(ROOT/'smooth.csv', index=False, float_format='%.10g')
    keys = ['name', 'location', 'injection', 'shift']
    both = data['bat'].merge(data['asm'], on=keys, suffixes=('_bat', '_asm'), validate='1:1')
    both['both'] = both.passed_bat & both.passed_asm
    both['eclipsing'] = both.eclipse_bat & both.eclipse_asm
    tally = both.groupby(keys[1:]).agg(bat=('passed_bat', 'sum'), asm=('passed_asm', 'sum'),
                                      jointly=('both', 'sum'), eligible=('eclipsing', 'sum'))
    tally.to_csv(ROOT/'recovery.csv')
    records = []
    for r in both.query('location == 0 and injection == 0').itertuples():
        def val(key, b):
            return getattr(r, f'{key}_{b}')
        info = dict(name=r.name, eligible=r.eclipsing)
        for b in ('bat', 'asm'):
            f = df[(df.name == r.name) & (df.band == b)].iloc[0]
            info['z_'+b] = val('excess', b)/val('error', b)
            info['frac_'+b] = val('excess', b)/val('depth', b)
            info['smooth_'+b] = f.z
        records.append(info)
    results = pd.DataFrame(records)
    results.to_csv(ROOT/'comparison.csv', index=False, float_format='%.10g')
    print(results.round(3).to_string(index=False))
    print(tally)
    print(df.groupby('band')[['n', 'n_test']].sum())
    print(df[['band', 'name', 'window_hours', 'offset_first', 'offset_last']].round(3).to_string(index=False))


if __name__ == '__main__':
    run()
