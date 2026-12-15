"""Condition on the two detector strips and check neighbours on the same nine frames."""
import itertools,requests
from test import ROOT, np, pd, DTYPE, gain, save
from retrieve import SCR
from retrieve import IRSA, hashlib, verify
from reduce import ZERO, F0
from scipy.spatial import cKDTree

STAR = 6897435796240877312
RA, DEC = 321.162556, -8.536212
F = F0[4]*10**(-.4*ZERO[4])

def field():
    q = ("SELECT ra,dec,mjd,scan_id,frame_num,w1snr,w4sigflux,w4flux,w4x,w4y,w4rchi2,"
         "cc_flags,moon_masked,sso_flg,qual_frame FROM allsky_4band_p1bs_psd WHERE "
         f"CONTAINS(POINT(ra,dec),CIRCLE({RA},{DEC},0.18))=1 AND mjd BETWEEN 55328.06 AND 55329.07")
    path = SCR/'field.csv'
    if not path.exists():
        r = requests.get(IRSA,params={'QUERY':q,'FORMAT':'csv','LANG':'ADQL','MAXREC':100000},timeout=150)
        r.raise_for_status()
        assert r.content.startswith(b'ra,'), r.content[:150]
        path.write_bytes(r.content)
    print(hashlib.sha256(path.read_bytes()).hexdigest())
    d = pd.read_csv(path,dtype=DTYPE)
    assert len(d)<100000
    d['x']=(d.ra-RA)*3600*np.cos(np.radians(DEC))
    d['y']=(d.dec-DEC)*3600
    d['off']=np.hypot(d.x,d.y)
    return d

def permute(d):
    y,e,a,b = d[['f4','e4','cool4','hot4']].to_numpy().T
    label = (d.w4y>150).to_numpy()
    n = len(y)
    assert (n,label.sum())==(9,4)
    score = min(gain(y,e,a,b))
    total = np.zeros(2,dtype=int)
    wins = total.copy()
    seq = itertools.permutations(range(n))
    while block:=list(itertools.islice(seq,4096)):
        idx = np.array(block)
        u,v = gain(y,e,a[idx],b[idx])
        matched = np.minimum(u,v) >= score-1e-10
        same = (label[idx]==label[None,:]).all(1)
        total += [len(idx),same.sum()]
        wins += [matched.sum(),(matched&same).sum()]
    assert total.tolist()==[362880,2880]
    rows = []
    for j,key in enumerate(['free','strip']):
        r = pd.DataFrame({'y':y,'e':e,'a':a,'label':j*label})
        t = r[['y','a']]-r.groupby('label')[['y','a']].transform('mean')
        slope = (t.y*t.a).sum()/(t.a**2).sum()
        err = np.sqrt(((t.a*e)**2).sum())/(t.a**2).sum()
        rows.append(dict(test=key,permutations=total[j],at_least=wins[j],p=wins[j]/total[j],
                         amplitude=slope,formal_error=err))
    return pd.DataFrame(rows)

def nearby(q,d):
    frames = d[['scan_id','frame_num']].copy()
    frames['strip']=(d.w4y>150).astype(int)
    a = q.merge(frames,on=['scan_id','frame_num'])
    a = a[(a.off>15)&(a.w1snr>=10)&(a.qual_frame>0)&(a.sso_flg==0)&
          (a.cc_flags.str[3]=='0')&(a.moon_masked.str[3]=='0')&
          (a.w4rchi2<=5)&(a.w4sigflux>0)&a.w4flux.notna()].copy().reset_index(drop=True)
    tree = cKDTree(a[['x','y']])
    groups = tree.query_ball_tree(tree,1.5)
    seen = set()
    rows = []
    for indices in sorted(groups,key=lambda k:(-len(k),k[0])):
        if len(indices)<6 or seen.intersection(indices):
            continue
        g = a.iloc[indices]
        if g.scan_id.nunique()!=len(g) or min((g.strip==1).sum(),(g.strip==0).sum())<3:
            continue
        seen.update(indices)
        w = g[g.strip==1].w4flux.to_numpy()*F
        v = g[g.strip==0].w4flux.to_numpy()*F
        rows.append(dict(ra=g.ra.mean(),dec=g.dec.mean(),n=len(g),arcsec=g.off.mean(),
                   delta=w.mean()-v.mean(),robust=np.median(w)-np.median(v),
                   error=F*np.sqrt(sum((g.loc[g.strip==i,'w4sigflux']**2).sum()/(g.strip==i).sum()**2
                                      for i in [0,1]))))
    return pd.DataFrame(rows).sort_values('arcsec')

def run():
    verify()
    x = pd.read_csv(ROOT/'scans.csv',dtype=DTYPE)
    x = x[(x.source_id==STAR)&x.f4.notna()]
    q = field()
    d = x.merge(q[q.off<1.5][['scan_id','frame_num','w4x','w4y','w4flux']],on='scan_id',validate='one_to_one')
    assert len(d)==9 and np.allclose(d.f4,d.w4flux*F)
    d = d.drop(columns='w4flux')
    r = permute(d)
    m = d.w4y>150
    print(r.to_string(index=False),flush=True)
    print('strip means',d.groupby(m)[['cool4','f4']].mean().to_string(),flush=True)
    b = nearby(q,d)
    print(len(b),b.delta.median(),b.robust.median(),(b.delta>0).sum(),flush=True)
    save(b,'field.csv')
    save(d,'strips.csv')
    save(r,'order.csv')

if __name__ == '__main__':
    run()
