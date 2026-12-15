"""One-at-a-time injections using the frozen selection threshold at the other stars."""
from survey import *
PLAN=ROOT/'placements.csv'

def placements():
    rng=np.random.default_rng(2832557)
    out=[]
    stars=pd.read_csv(ROOT/'group.csv')
    for k,p in enumerate(CAT.itertuples()):
        g=Geometry(p)
        j=rng.choice(g.index)
        b=(p.pl_rade*6371./(p.st_rad*695700.))**2*1.e6/(1.-.30/3.-.22/6.)
        cut=stars[stars.tic!=p.tic].score.iloc[11]
        for tag,amt in [('zero',0.),('ppm50',50.),('ppm150',150.),('ppm500',500.),('disk01',b*.01),('disk10',b*.1)]:
            out.append(dict(code=k,tic=p.tic,planet=p.pl_name,radius=p.pl_rade,case=tag,power=amt,
                          full_disk=b,j=j,phase=ANGLES[j],half=g.half,threshold=cut))
    save(pd.DataFrame(out),'placements.csv')

def run(split):
    verify()
    work=pd.read_csv(PLAN)
    early=pd.read_csv(ROOT/'early.csv').set_index('planet')
    if split=='late':
        earlier=pd.read_csv(ROOT/'early_injected.csv')
        work=earlier[earlier.advance]
    files=pd.read_csv(ROOT/(split+'_files.csv'))
    rows=[]
    cache=SCR/'experiments'/sha('inject.py')[:12]/split
    cache.mkdir(exist_ok=True,parents=True)
    for k,batch in work.groupby('code',sort=True):
        p=CAT.iloc[k]
        assert p.pl_name==batch.planet.iloc[0]
        g=Geometry(p)
        flag=cache/f'{k:03}.json'
        if flag.exists():
            rows.extend(json.loads(flag.read_text()))
            continue
        seasons=files[(files.TICID==p.tic)&(files.status=='ok')].sector
        frames=[raw(int(p.tic),s) for s in seasons]
        local=[]
        for r in batch.itertuples(index=False):
            a=np.stack([evaluate(g,f,['pdc','sap'],(r.j,r.power))[0] for f in frames])
            scores,z=table(g,a)
            if split=='early':
                good=scores[scores.eligible].sort_values(['score','j'],ascending=[False,True])
                best=good.iloc[0] if len(good) else None
                if r.case=='zero':
                    assert best is not None and best.j==early.loc[r.planet,'j']
                selected=-1 if best is None else int(best.j)
                near=best is not None and abs(wrap(best.phase-r.phase))<=g.half
                top=best is not None and best.score>r.threshold
                row=dict(**r._asdict(),selected=selected,peak=None if best is None else float(best.score),
                         near=bool(near),top=bool(top),advance=bool(near and top))
            else:
                result=scores.iloc[int(r.selected)]
                rank=test_rank(z,int(r.selected),r.tic)
                passed=result.eligible and result.score>0 and result.sap_ppm>0 and rank*12<=.05
                row=dict(**r._asdict(),late_rank=rank,late_ppm=float(result.median_ppm),
                         passes=bool(passed))
            local.append(row)
        flag.write_text(json.dumps(local))
        rows.extend(local)
        if k%10==0:print(time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),split,k,len(rows),flush=True)
    d=pd.DataFrame(rows)
    save(d,split+'_injected.csv')
    if split=='late':
        d=earlier.merge(d[['code','case','passes']],on=['code','case'],how='left',validate='one_to_one')
        d['passes']=d.passes==True
        groups=[]
        for tag,f in [('all',d),('small',d[d.radius<=3.]),('large',d[d.radius>3.])]:
            counts=f.groupby('case',sort=False).agg(n=('code','size'),median_ppm=('power','median'),
                in_window=('near','sum'),competitive=('top','sum'),tested=('advance','sum'),recovered=('passes','sum'))
            groups.append(counts.reset_index().assign(population=tag))
        save(pd.concat(groups),'recovery.csv')
        print(groups[0].to_string(index=False),flush=True)

if __name__=='__main__':
    if '--plan' in sys.argv:placements()
    else:run('late' if '--late' in sys.argv else 'early')
