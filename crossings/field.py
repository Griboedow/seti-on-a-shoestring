"""Swap in stars on the same CCD at the same spacecraft times."""
from score import np,pd,ROOT,verify,load,point,DISC,GRID,save
from intersect import orbit,C,YEAR,sky

def replace(o,candidate,other,k,t=None):
    if t is None:t=getattr(candidate,'tdb'+k)
    direction=sky(getattr(other,'RA'+k),getattr(other,'Dec'+k))
    original=np.array([candidate.nx,candidate.ny,candidate.nz])
    scale=getattr(candidate,'scale'+k)/(1.+o(getattr(candidate,'tdb'+k),1)@original/C)
    # Force the control to follow the same observer-time grid as the target.
    row=other._replace(**{'bjd'+k:t+o(t)@direction/C,
                          'scale'+k:scale*(1.+o(t,1)@direction/C)})
    return load(row,k,False)

def swaps(o,candidate,stars):
    a,b=[load(candidate,k,False) for k in '12']
    for k in '12':
        same=stars.tic!=candidate.tic
        for key in ('sector','Camera','CCD'):
            same&=stars[key+k]==getattr(candidate,key+k)
        rows=[]
        for other in stars[same].itertuples():
            field=replace(o,candidate,other,k)
            if field is None:continue
            u,v=(field,b) if k=='1' else (a,field)
            rows.append([point(u,v,g)['score'] for g in (DISC,GRID)])
        for g,grid in enumerate((DISC,GRID)):
            actual=point(a,b,grid)['score']
            scores=np.array([v[g] for v in rows])
            usable=int(np.isfinite(scores).sum())
            beat=int((scores>=actual).sum()) if np.isfinite(actual) else None
            yield dict(tic=candidate.tic,swapped_passage=k,half=['approach','departure'][g],
                       target=actual,usable=usable,ties_or_better=beat,
                       best=np.nanmax(scores) if usable else np.nan)

def time_controls(o,candidate):
    a,b=[load(candidate,k,False) for k in '12']
    for dt in [-1440.,-60.,0.,60.,1440.]:
        yield dict(tic=candidate.tic,offset_min=dt,kind='clock',
                   **point(a,(b[0]-dt,b[1],b[2]),GRID))
    t=candidate.tdb1+candidate.years*YEAR
    c=replace(o,candidate,candidate,'2',t)
    yield dict(tic=candidate.tic,offset_min=(t-candidate.tdb2)*1440.,kind='annual',
               **point(a,c,GRID))

def run():
    verify(True)
    assert (ROOT/'tests.csv').is_file()
    stars=pd.read_csv(ROOT/'targets.csv')
    pred=pd.read_csv(ROOT/'predictions.csv')
    o=orbit()
    rows=[]
    times=[]
    for r in stars[stars.tic.isin(pred.tic)].itertuples():
        rows.extend(swaps(o,r,stars))
        times.extend(time_controls(o,r))
        print(r.tic,flush=True)
    save(pd.DataFrame(rows),'swaps.csv')
    save(pd.DataFrame(times),'clocks.csv')
    verify(True)
if __name__=='__main__':run()
