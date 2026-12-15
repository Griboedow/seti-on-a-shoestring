"""Reproduce the two relay halves with only the local filter changed."""
from filters import (HERE,RELAY,SCR,KEY,DAY,old,original,np,pd,paired,diagnostics,cadence_rows)
from itertools import combinations
import argparse
import hashlib
import json
import time
from datetime import datetime,timezone

VARIANTS = ('median_median','line_line','median_line')
LOCK = json.loads((RELAY/'lock.json').read_text())


def verify_inputs():
    assert original.inputs()==LOCK['inputs']
    assert original.digest('predictions.csv')==LOCK['predictions']
    assert original.digest('early_files.csv')==LOCK['manifest']


def cache_dir():
    h = hashlib.sha256()
    for path in [HERE/'filters.py',HERE/'audit.py',RELAY/'lock.json']:
        h.update(path.read_bytes().replace(b'\r\n',b'\n'))
    folder = SCR/h.hexdigest()[:14]
    folder.mkdir(exist_ok=True)
    return folder


def score_host(kic,split):
    planets = list(old.PLANETS[old.PLANETS.kepid==kic].itertuples())
    keys = [(p.kepoi_name,r.kepoi_name) for p in planets for r in planets if p!=r]
    totals = {k:(old.Total(),old.Total(),np.zeros(6)) for k in keys}
    records = []
    ratios = []
    empty = []
    for q in old.load(kic,split):
        pp = paired(q)
        f,g,s,u = pp[:4]
        if np.isfinite(s):
            ratios.append(float(u/s))
        else:
            empty.append(q.number)
        info = diagnostics(q,pp)
        info['event'] = np.zeros(len(f),bool)
        add = np.where(info['valid'],DAY*info['offset'],np.nan)
        state = {p.kepoi_name:old.orbit(q.t,p) for p in planets}
        rot = old.offsets(q)
        for p,r in combinations(planets,2):
            def terms(flux):
                return old.corners(q.t,flux,p.koi_period,r.koi_period)[0]
            cm,cl,cr = terms(f),terms(g),terms(add)
            use = np.isfinite(cm[0])
            assert np.array_equal(use,np.isfinite(cl[0]))
            assert np.array_equal(use,np.isfinite(cr[0]))
            dr = cr[0]-cr[1]-cr[2]+cr[3]
            for a,b,rev in [(p,r,False),(r,p,True)]:
                src,dst = a.kepoi_name,b.kepoi_name
                med,lin,geom = totals[src,dst]
                w = old.visible(state[src],state[dst],b.r_R)
                med.add(q,w,cm[[0,2,1,3]] if rev else cm,rot)
                lin.add(q,w,cl[[0,2,1,3]] if rev else cl,rot)
                j = use&(w>0)
                info['event'] |= j
                off = info['offset'][j]
                mass = w[j]
                geom += [mass.sum(),mass@(off!=0.),mass@(off>=2.),mass@(off<=-2.),
                         mass@cr[0,j],mass@dr[j]]
        records.append(info)
    rows = []
    null = []
    for key in keys:
        med,lin,geom = totals[key]
        m,z1 = med.finish()
        l,z2 = lin.finish()
        for name in ['eligible','episodes','quarters','samples','weight2','empty_rotations']:
            assert m[name]==l[name],(kic,split,key,name)
        row = dict(kic=kic,src=key[0],dst=key[1],eligible=m['eligible'],episodes=m['episodes'],
                   quarters=m['quarters'],samples=m['samples'],weight2=m['weight2'],weight=geom[0])
        for method,output in [('median',m),('line',l)]:
            for name in ['z','rank','direct','score','positive']:
                row[method+'_'+name] = output[name]
        for j,name in enumerate(['altered','plus2','minus2','ramp_direct','ramp_contrast'],1):
            row[name] = geom[j]/geom[0] if geom[0]>0 else None
        row['shift2'] = (geom[2]+geom[3])/geom[0] if geom[0]>0 else None
        rows.append(row)
        null.append([z1,z2])
    return rows,cadence_rows(kic,records),ratios,empty,np.array(null)


def product(early,late,values):
    assert np.array_equal(early[KEY].to_numpy(),late[KEY].to_numpy())
    good = early.eligible.to_numpy()&late.eligible.to_numpy()
    if not good.any():
        return None
    before = early.loc[good,['median_z','line_z']].to_numpy()
    return np.array([(before[:,x,None]*values[good,y,:]).mean(axis=0)
                     for x,y in [(0,0),(1,1),(0,1)]])


def save(path,data):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,default=lambda x:x.item(),allow_nan=False))
    tmp.replace(path)


def compute(split,folder,kic):
    rows,cadences,ratios,empty,values = score_host(kic,split)
    has_product = False
    if split=='late':
        early = json.loads((folder/f'early_{kic}.json').read_text())['rows']
        prod = product(pd.DataFrame(early),pd.DataFrame(rows),values)
        if prod is not None:
            np.save(folder/f'population_{kic}.npy',prod)
            has_product = True
    save(folder/f'{split}_{kic}.json',dict(rows=rows,cadences=cadences,scale_ratios=ratios,
                                      empty=empty,has_product=has_product))


def pooled(folder,ids,eligible):
    mats = [np.load(folder/f'population_{i}.npy') for i in ids]
    out = []
    for label,v in zip(VARIANTS,np.mean(mats,axis=0)):
        out.append(dict(method=label,hosts=len(ids),pairs=eligible,mean_product=v[0],
                        rank=(1+np.sum(v[1:]>=v[0]))/len(v),null_avg=np.mean(v[1:]),null_sd=np.std(v[1:])))
    table = pd.DataFrame(out)
    path = RELAY/'population.json'
    if path.exists():
        ref = json.loads(path.read_text())
        for k in ref:
            assert np.isclose(out[0][k],ref[k],rtol=1.e-9,atol=1.e-10),(k,out[0][k],ref[k])
    write(table,'population.csv')
    print(table.round(6).to_string(index=False),flush=True)


def write(frame,name):
    frame.to_csv(HERE/name,index=False,float_format='%.11g',lineterminator='\n')


def collect(split,folder,ids):
    verify_inputs()
    rows,cadences,ratios,products = [],[],[],[]
    empty = {}
    for kic in ids:
        x = json.loads((folder/f'{split}_{kic}.json').read_text())
        rows.extend(x['rows'])
        cadences.extend(x['cadences'])
        ratios.extend(x['scale_ratios'])
        if x['empty']:
            empty[kic] = x['empty']
        if x['has_product']:
            products.append(kic)
    d = pd.DataFrame(rows)
    reference = pd.read_csv(RELAY/f'{split}.csv')
    assert len(d)==1578 and d.kic.nunique()==357
    assert np.array_equal(d[KEY].to_numpy(),reference[KEY].to_numpy())
    for name in ['eligible','episodes','quarters','samples','weight2']:
        np.testing.assert_allclose(d[name],reference[name],rtol=1.e-10,atol=1.e-9)
    for name in ['z','rank','score','positive','direct']:
        np.testing.assert_allclose(d['median_'+name],reference[name],rtol=1.e-10,atol=1.e-9)
    write(d,f'{split}.csv')
    write(pd.DataFrame(cadences),f'{split}_cadences.csv')
    q = np.quantile(ratios,[.05,.5,.95])
    print(split,'verified original scores, eligible',int(d.eligible.sum()),'quarters',len(ratios),
          'empty',empty,'scale ratios',q,flush=True)
    save(HERE/f'{split}_checks.json',dict(quarters_with_scale=len(ratios),empty_quarters=empty,
         scale_ratio_p05_p50_p95=list(q),max_abs_original_z_error=float(abs(d.median_z-reference.z).max()),
         max_abs_original_rank_error=float(abs(d.median_rank-reference['rank']).max())))
    if split=='late':
        before = pd.read_csv(HERE/'early.csv')
        pooled(folder,products,int((d.eligible&before.eligible).sum()))


def run(split,watch=False):
    verify_inputs()
    ids = list(map(int,old.PLANETS.kepid.unique()))
    folder = cache_dir()
    if split=='late':
        assert all((folder/f'early_{i}.json').exists() for i in ids), 'Run the early half first'
    todo = set(ids)
    while True:
        for kic in sorted(todo):
            if not (old.SCR/str(kic)/f'{split}.json').exists():
                continue
            if not (folder/f'{split}_{kic}.json').exists():
                compute(split,folder,kic)
            todo.remove(kic)
            if len(todo)%10==0 or len(todo)<5:
                print(datetime.now(timezone.utc).isoformat(timespec='seconds'),split,'remaining',len(todo),flush=True)
        required = [f'{split}.csv',f'{split}_files.csv']
        if split=='late':
            required += ['population.json','checked.csv']
        missing = [x for x in required if not (RELAY/x).is_file()]
        if not todo and not missing:
            break
        if not watch:
            print('Incomplete:',len(todo),'stars, missing files',missing,flush=True)
            return
        time.sleep(120)
    collect(split,folder,ids)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('split',choices=['early','late'])
    parser.add_argument('--watch',action='store_true',help='Wait for the original survey to finish this half')
    args = parser.parse_args()
    run(args.split,args.watch)
