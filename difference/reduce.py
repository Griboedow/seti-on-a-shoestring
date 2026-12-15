"""Reduce per-frame WISE counts to signed mJy per scan."""
from retrieve import ROOT, SCR, np, pd, DTYPE, verify, gzip, hashlib, save, sys
import io

F0 = {2:171787., 3:31674., 4:8363.}
ZERO = {2:19.596, 3:17.800, 4:12.945}
KEYS = ['source_id','scan_id']

def data(side):
    parts = []
    for r in pd.read_csv(ROOT/f'{side}_files.csv').itertuples():
        body = gzip.decompress((SCR/r.file).read_bytes())
        assert hashlib.sha256(body).hexdigest() == r.sha256
        parts.append(pd.read_csv(io.BytesIO(body), dtype=DTYPE))
    d = pd.concat(parts,ignore_index=True).merge(pd.read_csv(ROOT/'targets.csv.gz'),
                                                on='source_id',validate='many_to_one')
    dt = (d.mjd-57388.5)/365.25
    dx = ((d.ra-d.RA_ICRS+180.)%360.-180.)*3600*np.cos(np.radians(d.DE_ICRS))-dt*d.pmRA/1000.
    dy = (d.dec-d.DE_ICRS)*3600-dt*d.pmDE/1000.
    d['off'] = np.hypot(dx,dy)
    d = d[(d.off <= 1.5) & (d.qual_frame > 0) & (d.sso_flg == 0)]
    return d.sort_values('off').drop_duplicates(KEYS+['frame_num'])

def good(d,j):
    k = 'w'+str(j)
    return ((d.cc_flags.str[j-1]=='0') & (d.moon_masked.str[j-1]=='0') &
            (d[k+'rchi2']<=5.) & (d[k+'sat']==0.) &
            (d[k+'sigflux']>0) & np.isfinite(d[k+'flux']))

def scans(late=False):
    if late:
        verify()
    side = 'late' if late else 'early'
    bands = (4,) if late else (2,3)
    d = data(side)
    used = np.logical_and.reduce([good(d,j).to_numpy() for j in bands])
    d = d[used].copy()
    print(side,len(d),'clean frames')
    q = d.groupby(KEYS).agg(mjd=('mjd','mean'),frames=('mjd','size'))
    for j in bands:
        k = f'w{j}'
        scale = F0[j]*10**(-.4*ZERO[j])
        w = (d[k+'sigflux']*scale)**(-2.)
        d['num'] = w*d[k+'flux']*scale
        d['den'] = w
        z = d.groupby(KEYS)[['num','den']].sum()
        q[f'f{j}'] = z.num/z.den
        q[f'e{j}'] = 1./np.sqrt(z.den)
    q = q.reset_index().sort_values(['source_id','mjd'])
    if not late:
        visit = q.groupby('source_id').mjd.diff().gt(10).cumsum()
        q['visit'] = visit
        q = q[q.groupby(['source_id','visit']).scan_id.transform('size') >= 10]
        q = q[q.visit == q.groupby('source_id').visit.transform('min')].drop(columns='visit')
    for j in bands:
        typical = q.groupby('source_id')[f'f{j}'].transform('median')
        q[f'e{j}'] = np.hypot(q[f'e{j}'], .01*typical)
    return q

if __name__ == '__main__':
    late = '--late' in sys.argv
    d = scans(late)
    print(d.source_id.nunique(),'stars',len(d),'scans')
    save(d, SCR/('late.csv.gz' if late else 'early.csv.gz'))
