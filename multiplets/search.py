"""Two-carrier kinematic consistency test for an unknown radial velocity."""
from pathlib import Path
import numpy as np,pandas as pd,sys,json
from itertools import combinations
ROOT=Path(__file__).resolve().parent
NET=ROOT.parent/'network'
sys.path.insert(0,str(NET))
from filter import nearest
def load():
    m=pd.read_csv(NET/'scans.csv')
    files=sorted((NET/'reduced').glob('*.npz'))
    z=[]
    for f in files:
        with np.load(f) as a:
            z.append(np.array([a['freq'],a['drift'],a['snr']],dtype='f8'))
    a=np.concatenate(z,axis=1)
    assert a.shape==(3,28858709)
    return m,a
def use(b,off):
    f,d,s=b
    k=np.argsort(f)
    # Strictly more than 2 kHz on both sides.
    delta=np.diff(f[k])
    iso=(np.r_[np.inf,delta]>2000)&(np.r_[delta,np.inf]>2000)
    idx=k[iso]
    idx=idx[(s[idx]>=25)&(d[idx]!=0)&(f[idx]>=1.1e9)&(f[idx]<1.9e9)&((f[idx]<1.2e9)|(f[idx]>1.35e9))]
    return idx[nearest(off,f[idx])>600]
def make_pairs(a):
    f,d,s=a
    i,j=np.triu_indices(len(f),k=1)
    ratio=f[j]/f[i]
    ok=((f[j]-f[i])>=1e6)&(abs(d[j]-ratio*d[i])<=.02)
    return np.c_[i[ok],j[ok]]
def test(v,w,dt,backward=False):
    first,ia=v
    second,ib=w
    if not len(ia) or not len(ib):return []
    fa=first[0,ia]
    fb=second[0,ib]
    ra=fa[:,1]/fa[:,0]
    rb=fb[:,1]/fb[:,0]
    order=np.argsort(rb)
    r=rb[order]
    lo=np.searchsorted(r,ra*(1-1.e-8))
    hi=np.searchsorted(r,ra*(1+1.e-8),side='right')
    out=[]
    for i in np.flatnonzero(hi>lo):
        for j in order[lo[i]:hi[i]]:
            dif=fb[j,0]-fa[i,0]
            slope=(first[1,ia[i,0]]+second[1,ib[j,0]])/2.
            residual=dif-(-1 if backward else 1)*slope*dt
            if 10<=abs(dif)<=5000 and abs(residual)<=25:
                out.append((i,j,(ra[i]/rb[j]-1)*1e9,residual))
    return out
def groups(m):
    # Work with genuine triplets in the archive and three interleaved comparison
    # visits, not an arbitrary matching between nearby nights.
    out=[]
    for (run,name),on in m[m.on].groupby(['run','name']):
        t=on.sort_values('mjd')
        for k in range(0,len(t)-2,3):
            block=t.iloc[k:k+3]
            if (block.mjd.max()-block.mjd.min())*86400>2100:continue
            u=m[(m.run==run)&~m.on].sort_values('mjd')
            offs=[]
            for row in block.itertuples():
                q=u[(u.mjd>row.mjd)&((u.mjd-row.mjd)*86400<600)]
                if len(q):offs.append(int(q.index[0]))
            if len(set(offs))==3:out.append((run,name,block.index.tolist(),offs))
    return out
def main():
    m,a=load()
    triples=groups(m)
    print('triples',len(triples),flush=True)
    records=[]; data={};all_off={};counts=[]
    for i in sorted(set(i for _,_,x,y in triples for i in x+y)):
        row=m.iloc[i]
        off=m[(m.run==row.run)&(m.on!=row.on)&((m.mjd-row.mjd).abs()<1900/86400)]
        if len(off)<2:continue
        obs=a[:,row.start:row.stop]
        offreq=np.sort(np.concatenate([a[0,q.start:q.stop] for q in off.itertuples()]))
        ix=use(obs,offreq)
        sub=np.vstack([obs[:,ix],row.start+ix])
        pr=make_pairs(sub[:3])
        data[i]=(sub,pr)
        counts.append(dict(scan=i,on=row.on,n=len(ix),pairs=len(pr),eligible=len(off)))
        all_off[i]=off.index.tolist()
    df=pd.DataFrame(counts)
    print(df.groupby('on')[['n','pairs']].agg(['size','sum','max']),flush=True)
    df.to_csv(ROOT/'scan_counts.csv',index=False)
    complete=[]
    for run,name,prim,ref in triples:
        if not all(i in data for i in prim+ref):continue
        complete.append((run,name,prim,ref))
        for on,seq in [(True,prim),(False,ref)]:
            for i,j in combinations(seq,2):
                dt=(m.mjd[j]-m.mjd[i])*86400
                for back in [False,True]:
                    for e,g,rat,pred in test(data[i],data[j],dt,back):
                        sub1,p1=data[i];sub2,p2=data[j]
                        first=sub1[:,p1[e]];second=sub2[:,p2[g]]
                        records.append(dict(name=name,run=run,on=on,reverse=back,scan1=i,scan2=j,dt=dt,ratio_ppb=rat,residual_hz=pred,
                           row_a=int(first[3,0]),row_b=int(first[3,1]),row_c=int(second[3,0]),row_d=int(second[3,1]),
                           hz_a=first[0,0],hz_b=first[0,1],hz_c=second[0,0],hz_d=second[0,1],d_a=first[1,0],d_b=first[1,1],d_c=second[1,0],d_d=second[1,1]))
    checks=pd.DataFrame(records,columns=list(records[0]) if records else ['name','run','on','reverse','scan1','scan2'])
    checks.to_csv(ROOT/'matches.csv',index=False)
    summary=dict(triplets=len(triples),complete=len(complete),distinct=len(set(x[1] for x in complete)),tests=[])
    for on in [True,False]:
        for back in [False,True]:
            z=checks[(checks.on==on)&(checks.reverse==back)]
            ids=[j for item in complete for j in item[2 if on else 3]]
            qq=df[df.scan.isin(ids)]
            summary['tests'].append(dict(primary=on,reverse=back,scans=len(qq),lines=int(qq.n.sum()),pairs=int(qq.pairs.sum()),matches=len(z),fields=z.name.nunique()))
    print(summary,flush=True)
    (ROOT/'summary.json').write_text(json.dumps(summary,indent=2))
    # Artificial clock in each of two visits. No line in reference scans.
    rng=np.random.default_rng(12807)
    recover=[]
    for run,name,prim,ref in complete:
        i,j=prim[:2]
        dt=(m.mjd[j]-m.mjd[i])*86400
        center=rng.uniform(1.352e9,1.739e9)
        f=np.array([center,center+rng.uniform(1.e7,1.5e8)])
        slope=rng.choice([-1,1])*rng.uniform(.035,1.3)*f/f[0]
        signal=[]
        for scan,time in [(i,0.),(j,dt)]:
            r=m.iloc[scan]
            orig=a[:,r.start:r.stop]
            injected=np.vstack([np.rint((f+slope*time)/2.8)*2.8,np.round(slope/.01)*.01,[35,35]])
            b=np.c_[orig,injected]
            offreq=np.sort(np.concatenate([a[0,m.start[q]:m.stop[q]] for q in all_off[scan]]))
            ix=use(b,offreq)
            sig=b[:,ix[ix>=orig.shape[1]]]
            signal.append((sig,make_pairs(sig)))
        recover.append(dict(name=name,run=run,hz_a=f[0],hz_b=f[1],drift_a=slope[0],found=bool(test(*signal,dt)),wrong_sign=bool(test(*signal,dt,True))))
    df=pd.DataFrame(recover)
    df.to_csv(ROOT/'injections.csv',index=False)
    print('injected',len(df),'recovered',df.found.sum(),'reversed',df.wrong_sign.sum(),flush=True)
if __name__=='__main__':main()

