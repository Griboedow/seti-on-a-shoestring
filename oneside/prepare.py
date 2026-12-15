"""Partition pre-2019 scans by whole visit. No photometric ranking here."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'reversal'))
from measure import clean,TARGETS,np,pd
from retrieve import verify,hashlib
INDEX=TARGETS.set_index('source_id')
SPLIT=57570.

def save(d,name):
    d.to_csv(ROOT/name,index=False,lineterminator='\n',float_format='%.15g')

def partition(visit,seed):
    v,j=np.unique(visit,return_inverse=True)
    order=np.arange(len(v))
    coin=np.random.default_rng(seed).integers(0,2,size=(len(v)+3)//4)
    held=((order%4==1)|(order%4==2))^coin[order//4].astype(bool)
    return held[j]

def assign(sid,q):
    # A visit straddling the boundary belongs entirely to one era.
    late=q.groupby('visit').mjd.transform('median').ge(SPLIT)
    z=q[(q.f1>5*q.e1)&(q.f2>5*q.e2)].copy()
    z['era']=late.loc[z.index].astype(int)
    z['held']=False
    for era,g in z.groupby('era'):
        z.loc[g.index,'held']=partition(g.visit.to_numpy(),[int(sid),int(era),5391])
    counts=z.groupby(['era','held']).visit.agg(['size','nunique'])
    if len(counts)<4 or counts['size'].min()<16 or counts['nunique'].min()<2:
        return
    r=INDEX.loc[sid]
    z['phase']=((z.bjd-r.reference_time)*r.frequency-r.p_phase)%1.
    z['y']=np.log(z.f2/z.f1)
    z['error']=np.hypot(z.e1/z.f1,z.e2/z.f2)
    return z[['source_id','visit','mjd','phase','y','error','era','held']]

def read(held):
    with np.load(SCR/('reserved.npz' if held else 'training.npz'),allow_pickle=False) as a:
        return pd.DataFrame({k:a[k] for k in a.files})

def run():
    verify()
    pieces=[]
    rows=0
    stars=0
    counts=0
    for j,c in enumerate(pd.read_csv(ROOT.parent/'reversal/early_files.csv').itertuples()):
        rows+=c.rows
        for sid,q,_ in clean(c):
            stars+=1
            counts+=len(q)
            z=assign(sid,q)
            if z is not None:
                pieces.append(z)
        if j%40==0:
            print(j,stars,len(pieces),flush=True)
    d=pd.concat(pieces,ignore_index=True)
    assert d.source_id.nunique()==len(pieces)
    assert d.groupby(['source_id','visit']).held.nunique().max()==1
    summary=[]
    for held,g in d.groupby('held'):
        file='reserved.npz' if held else 'training.npz'
        a={k:g[k].to_numpy() for k in g.columns if k!='held'}
        with (SCR/file).open('wb') as f:
            np.savez_compressed(f,**a)
        summary.append(dict(held=held,frames=rows,clean_stars=stars,clean_scans=counts,
               stars=g.source_id.nunique(),scans=len(g),visits=len(g.drop_duplicates(['source_id','visit']))))
    s=pd.DataFrame(summary)
    print(s)
    save(s,'coverage.csv')
    verify()

if __name__=='__main__': run()
