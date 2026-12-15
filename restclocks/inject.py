"""Plant one synchronized network at a time without quadratic rescans."""
from screen import *
SIZES=[4,8,12]

def impose(d,k,rng):
    face=d.face.to_numpy()
    faces=rng.choice(np.arange(12),k,replace=False)
    ids=np.array([rng.choice(np.flatnonzero(face==f)) for f in faces])
    mod=d.copy()
    cols=['w1','w2','ratio','sep']
    mod.loc[ids,cols]=np.repeat(d.loc[[ids[0]],cols].to_numpy(),k,axis=0)
    centre=d.y.iat[ids[0]]+d.v.iat[ids[0]]
    mod.loc[ids,'y']=centre-d.v.to_numpy()[ids]+rng.normal(size=k)*d.s.to_numpy()[ids]
    return mod,ids

def replace_edges(edges,d,ids):
    i,j,dy,s=edges
    affected=np.zeros(len(d),dtype=bool)
    affected[ids]=True
    keep=~(affected[i]|affected[j])
    pcols=['w1','w2','ratio','sep']
    shape=d[pcols].to_numpy()
    face=d.face.to_numpy()
    v=d.y.to_numpy()
    sig=d.s.to_numpy()
    a=[];b=[]
    for r in ids:
        delta=np.abs(v-v[r])
        ok=(face!=face[r])&(delta>=20.)&(delta<=640.)
        ok&=(~affected)|(np.arange(len(v))>r)
        q=np.flatnonzero(ok)
        q=q[np.all(abs(shape[q]-shape[r])<=np.array([np.log(1.3)]*3+[.025]),axis=1)]
        a.append(np.where(v[q]<v[r],q,r));b.append(np.where(v[q]<v[r],r,q))
    left=np.concatenate(a);right=np.concatenate(b)
    return (np.r_[i[keep],left],np.r_[j[keep],right],np.r_[dy[keep],v[right]-v[left]],
            np.r_[s[keep],np.hypot(sig[left],sig[right])])

def test(d):
    assert set(d.face)==set(range(12))
    edges=eligible(d)
    f=d.face.to_numpy()
    v=d.v.to_numpy()
    background=pd.read_csv(ROOT/'controls.csv').to_numpy()
    rng=np.random.default_rng(1089173)
    output=[]
    for n in SIZES:
        for index in range(100):
            m,ids=impose(d,n,rng)
            current=replace_edges(edges,m,ids)
            if index==0:
                a=eligible(m)
                assert sorted(zip(*a[:2]))==sorted(zip(*current[:2]))
            nums=result(current,v,f)
            rank=(1+np.sum(background>=nums,axis=0))/(1+len(background))
            i,j=match(current,v)
            use=np.isin(i,ids)&np.isin(j,ids)
            deg=faces(i[use],j[use],f)[1].max(initial=0)
            rec=dict(size=n,trial=index,planted=n*(n-1)//2,found=use.sum(),reached=deg,
                     pairs=nums[0],others=nums[1],rank=rank[0],network=rank[1],
                     pass_pairs=rank[0]<=.025,pass_network=(nums[1]>=3 and rank[1]<=.025))
            if index<5:
                groups=blocks(m)
                sh=np.random.default_rng(89553+100*n+index)
                sim=np.array([result(current,scramble(v,groups,sh),f) for _ in range(499)])
                p=(1+np.sum(sim>=nums,axis=0))/500.
                rec.update(recomputed_pairs=p[0],recomputed_network=p[1])
            output.append(rec)
        save(output,'injections.csv')
        print(n,pd.DataFrame(output[-100:])[['planted','found','pass_pairs','pass_network']].sum().to_dict(),flush=True)
    view=pd.DataFrame(output).groupby('size',as_index=False).agg(
       trials=('trial','size'),possible=('planted','sum'),matched=('found','sum'),median_neighbours=('reached','median'),
       pair_threshold=('pass_pairs','sum'),network_threshold=('pass_network','sum'))
    save(view,'sensitivity.csv')

if __name__=='__main__':
    if '--watch' in sys.argv:
        while not (ROOT/'matches.csv').exists():time.sleep(60)
    test(pd.read_parquet(SCR/'sample.parquet'))
