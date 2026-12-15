"""Apply a common statistic to consecutive groups of sectors at each star."""
from model import *
import json,sys,hashlib,time

def sha(path):
    return hashlib.sha256((ROOT/path).read_bytes().replace(b'\r\n',b'\n')).hexdigest()

def inputs():
    return {f:sha(f) for f in ['protocol.md','population_plan.md','model.py','survey.py','retrieve.py',
            'seasons.csv','mask.csv','planets.csv','../sync/archive.py','../sync/metadata.py']}

def verify():
    frozen=json.loads((ROOT/'lock.json').read_text())
    assert inputs()==frozen['inputs']
    assert all(sha(f)==v for f,v in frozen['outputs'].items())

def calculate(g,sectors):
    a=[];sizes=[]
    for number in sectors:
        amp,n=evaluate(g,raw(g.p.tic,number),['pdc','sap'])
        a.append(amp);sizes.append(n)
    return np.stack(a,axis=0),np.array(sizes)

def table(g,a):
    z,n,score,pos,median=scale_rows(a[:,:,0])
    _,m,sap_score,sap_positive,sap_median=scale_rows(a[:,:,1])
    return pd.DataFrame(dict(tic=g.p.tic,planet=g.p.pl_name,j=np.arange(len(ANGLES)),phase=ANGLES,
               hours=g.duration*24,radius=g.p.pl_rade,geometric=g.ok,n=n,score=score,positive=pos,
               median_ppm=median,eligible=(n>=3)&(3*pos>=2*n)&(median>0),sap_score=sap_score,
               sap_positive=sap_positive,sap_ppm=sap_median)),z

def folder():
    label=hashlib.sha256(json.dumps(inputs(),sort_keys=True).encode()).hexdigest()[:10]
    return SCR/'fits'/label

def result_file(split,k):
    return folder()/f'{split}_{k:03}.npz'

def getdata(split,k):
    with np.load(result_file(split,k)) as f:
        return f['a'],f['rows'],f['sectors']

def score_all(split):
    if split=='late':verify()
    folder().mkdir(exist_ok=True,parents=True)
    metadata=pd.read_csv(ROOT/f'{split}_files.csv')
    files=metadata[metadata.status=='ok']
    meta=inputs()
    frames=[]
    for k,p in enumerate(CAT.itertuples()):
        g=Geometry(p)
        sec=files[files.TICID==p.tic].sector.to_numpy()
        if not len(sec):continue
        output=result_file(split,k)
        if not output.exists():
            amp,rows=calculate(g,sec)
            with output.with_suffix('.tmp').open('wb') as stream:
                np.savez_compressed(stream,a=amp,rows=rows,sectors=sec)
            output.with_suffix('.tmp').replace(output)
        a,rows,verify_sec=getdata(split,k)
        assert np.array_equal(sec,verify_sec)
        b,_=table(g,a)
        b['code']=k
        frames.append(b[b.geometric].copy())
        if k%10==0:print(time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),split,k,len(CAT),flush=True)
    assert inputs()==meta
    return pd.concat(frames,ignore_index=True)

def series(split,listings):
    rows=[]
    for r in listings.itertuples():
        a,sizes,sectors=getdata(split,r.code)
        z=scale_rows(a[:,:,0])[0]
        for i,s in enumerate(sectors):
            rows.append(dict(tic=r.tic,planet=r.planet,phase=ANGLES[r.j],sector=s,usable=sizes[i],
                 amplitude=a[i,r.j,0],z=z[i,r.j],aperture=a[i,r.j,1]))
    return pd.DataFrame(rows)

def save(d,f):
    d.to_csv(ROOT/f,index=False,float_format='%.12g',lineterminator='\n')

def early():
    all_data=score_all('early')
    eligible=all_data[all_data.eligible].sort_values(['score','planet','phase'],ascending=[False,True,True])
    stars=eligible.drop_duplicates('tic').copy()
    first=stars.head(12).copy()
    assert len(first)==12
    save(eligible.drop_duplicates('planet'),'early.csv')
    save(stars,'group.csv')
    save(first,'predictions.csv')
    save(series('early',first),'early_sectors.csv')
    state=dict(inputs=inputs(),outputs={f:sha(f) for f in ['early_files.csv','group.csv','predictions.csv','early_sectors.csv']})
    (ROOT/'lock.json').write_text(json.dumps(state,indent=2))
    print(len(eligible),eligible.planet.nunique(),len(stars),flush=True)
    print(first[['planet','phase','hours','n','positive','score','median_ppm','sap_ppm']].round(4).to_string(index=False))

def population(d,sel):
    rng=np.random.default_rng(283255)
    rows=[];draws=[]
    for r in sel.itertuples():
        view=d[(d.planet==r.planet)&(d.n>=3)]
        if len(view)<61 or not (view.j==r.j).any():continue
        ranks=(view.score.rank(method='average')-1)/(len(view)-1.)
        sap=(view.sap_score.rank(method='average')-1)/(len(view)-1.)
        rows.append(dict(tic=r.tic,planet=r.planet,j=r.j,radius=r.radius,phase=r.phase,n=len(view),
             fraction=ranks[view.j==r.j].iat[0],sap=sap[view.j==r.j].iat[0]))
        draws.append(rng.choice(ranks.to_numpy(),19999))
    group=pd.DataFrame(rows)
    sims=np.array(draws)
    save(group,'late_group.csv')
    output=[]
    for label,idx in [('all',np.ones(len(group),bool)),('small',group.radius.to_numpy()<=3.)]:
        observed=group.fraction.to_numpy()[idx].mean()
        rank=(1+np.sum(sims[idx].mean(axis=0)>=observed-1.e-12))/20000
        output.append(dict(sample=label,n=idx.sum(),mean=observed,sap=group.sap.to_numpy()[idx].mean(),
                 rank=rank,adjusted=min(1.,rank*2),passes=rank<=.025))
    save(pd.DataFrame(output),'population.csv')
    print(output)

def late():
    verify()
    d=score_all('late')
    frozen=pd.read_csv(ROOT/'predictions.csv')
    check=frozen[['tic','planet','j']].merge(d,how='left',validate='one_to_one')
    assert len(check)==12
    ranks=[]
    for r in check.itertuples():
        if not np.isfinite(r.n) or r.n<3:
            ranks.append(np.nan)
            continue
        a,_,_=getdata('late',int(r.code))
        z=scale_rows(a[:,:,0])[0]
        ranks.append(test_rank(z,r.j,r.tic))
    check['rank']=ranks
    check['adjusted']=np.minimum(1.,12*check['rank'])
    check['passes']=(check.adjusted<=.05)&(check.eligible==True)&(check.score>0)&(check.sap_ppm>0)
    save(check,'checked.csv')
    save(series('late',frozen),'late_sectors.csv')
    print(check[['planet','phase','n','positive','score','median_ppm','sap_ppm','rank','passes']].round(4).to_string(index=False))
    population(d,pd.read_csv(ROOT/'group.csv'))
    verify()

if __name__=='__main__':
    split='late' if '--late' in sys.argv else 'early'
    if '--watch' in sys.argv:
        while not (ROOT/f'{split}_files.csv').exists():time.sleep(30)
    if split=='early':early()
    else:late()
