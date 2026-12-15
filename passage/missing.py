"""Departures with unusable arrivals. The timing and main Q14 criterion are fixed."""
from quarters import centered,p,ROOT,np,pd,kepler
from filters import original_mask
KIC=11361646
TRIP=next(pd.read_csv(ROOT/'predictions.csv').query('kic==@KIC').itertuples())
FIELDS=['PDCSAP_FLUX','SAP_FLUX','LINE','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2','SAP_BKG']

def data(q):
    ph,a,b=p.indices(q,TRIP)
    z,s=p.measure(q)
    valid=np.isfinite(z[a])
    complete=valid & np.isfinite(z[b])
    miss=valid & ~np.isfinite(z[b])
    # Even adjacent opportunities at these periods are far enough apart.
    assert min(TRIP.travel,TRIP.synodic-TRIP.travel)>4*kepler.CADENCE
    ids=miss & (ph==0)
    old=np.concatenate([a[complete & (ph==0)],b[complete & (ph==0)]])
    assert np.all(abs(old[:,None]-a[ids])>2)
    raw=original_mask(q)
    events=[]
    for i,j in zip(a[ids],b[ids]):
        reasons=[]
        for l in [j-1,j,j+1]:
            if l<0 or l>=len(raw):reasons.append('edge')
            elif not raw[l]:reasons.append('data_or_quality')
            elif not q.good[l]:reasons.append('transit_mask')
        if not reasons:reasons.append('baseline')
        events.append(dict(quarter=q.number,sample1=i,sample2=j,departure_bkjd=q.t[i],
                    arrival_bkjd=q.t[j],missing=' + '.join(sorted(set(reasons))),departure_z=z[i]))
    return dict(q=q,phase=ph[miss],idx=a[miss],complete=z[a[complete&(ph==0)]],
                launches=a[valid&(ph==0)],events=events,noise=s)

def stats(parts,field,amplitude=0.):
    total=np.zeros(p.N)
    n=np.zeros(p.N,int)
    for it in parts:
        q=it['q']
        if amplitude:
            add=np.zeros(len(q.t))
            add[(it['launches'][:,None]+np.arange(-1,2)).ravel()]=amplitude*it['noise']
            z=p.measure(q,extra=add)[0]
        elif field=='LINE':z=centered(q)
        else:z=p.measure(q,field)[0]
        x=z[it['idx']]
        ok=np.isfinite(x)
        n+=np.bincount(it['phase'][ok],minlength=p.N)
        total+=np.bincount(it['phase'][ok],weights=x[ok],minlength=p.N)
    score=np.divide(total,n,where=n>0,out=np.full(p.N,np.nan))
    keep=(n>=.7*n[0])&(n<=1.3*n[0])&(n>0)
    usable=n[0]>=6 and keep.sum()>=256
    rank=np.mean(score[keep]>=score[0]-1e-10) if usable else np.nan
    return dict(field=field,amplitude=amplitude,trips=n[0],mean=score[0],comparisons=keep.sum(),
                rank=rank,eligible=usable,passes=bool(usable and score[0]>0 and rank<=.05)),pd.DataFrame(
                dict(phase=np.arange(p.N),n=n,score=score,keep=keep))

def main():
    later=kepler.load(KIC,'late')
    groups={'Q14':[q for q in later if q.number==14],'other_late':[q for q in later if q.number!=14],
            'early':kepler.load(KIC,'early')}
    out=[];events=[]
    for group,frames in groups.items():
        parts=[data(q) for q in frames]
        complete=np.concatenate([it['complete'] for it in parts])
        if group=='Q14':
            assert len(complete)==14 and (complete>0).sum()==13
            assert np.isclose(complete.mean(),1.11597341098903,atol=1.e-9)
        for it in parts:events.extend(it['events'])
        for field in FIELDS:
            for amplitude in ([0.,.5,1.,2.] if field==FIELDS[0] else [0.]):
                result,dist=stats(parts,field,amplitude)
                if field==FIELDS[0] and amplitude==0:
                    dist.to_csv(ROOT/f'missing_{group}.csv',index=False,float_format='%.10g')
                out.append(dict(group=group,complete_n=len(complete),complete_pdc=complete.mean(),**result))
    d=pd.DataFrame(out)
    d.to_csv(ROOT/'missing.csv',index=False,float_format='%.10g')
    e=pd.DataFrame(events)
    e.to_csv(ROOT/'missing_trips.csv',index=False,float_format='%.12g')
    print(d[(d.group=='Q14')|((d.field=='PDCSAP_FLUX')&(d.amplitude==0))].round(5).to_string(index=False))
    print(e[e.quarter==14].round(3).to_string(index=False))

if __name__=='__main__':main()
