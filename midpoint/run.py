"""Choose on early data. Validate the frozen prediction without further fitting."""
import os
for v in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[v]='1'
from retrieve import ROOT,SCR,verify,save,light,name,sha,time,sys,json,np,pd,hashlib
from edges import learn,validate,metrics,Skip

LOCK=['protocol.md','selection.md','methods.md','targets.csv','files.csv','sample.py',
      'retrieve.py','eclipse.py','edges.py','run.py','ranking.csv','predictions.csv','controls.csv']

def fit(data):
    rows=[]
    for i,r in enumerate(data.itertuples(),1):
        p=name(r.tic,r.sector)[0]
        if '--watch' in sys.argv:
            while not p.exists() and not (ROOT/'files.csv').exists():time.sleep(10)
        if p.exists():
            t,y,mid=light(r)
            rec=learn(t,y,r,mid)
            rec['sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
        else:rec=dict(tic=r.tic,sector=r.sector,status='missing',gate=False)
        rows.append(rec)
        if i%50==0 or i in [1,len(data)]:
            print(time.strftime('%H:%M:%S',time.gmtime()),i,len(data),
                  sum(x['status']=='ok' for x in rows),sum(x['gate'] for x in rows),flush=True)
            save(pd.DataFrame(rows),'scratch/fitted.csv')
    return pd.DataFrame(rows)

def early():
    data=pd.read_csv(ROOT/'targets.csv')
    d=fit(data)
    if '--watch' in sys.argv:
        while not (ROOT/'files.csv').exists():time.sleep(10)
    m=pd.read_csv(ROOT/'files.csv')
    pd.testing.assert_series_equal(d.sha256,m.sha256)
    print(d.status.value_counts().to_dict(),flush=True)
    save(d,'ranking.csv')
    q=d[d.status=='ok'].sort_values(['score','tic'],ascending=[False,True]).head(16)
    save(q,'predictions.csv')
    w=data[['tic','sector']].copy()
    w['order']=[hashlib.sha256(f'occ:{k}'.encode()).hexdigest() for k in w.tic]
    save(w.sort_values('order')[['tic','sector']].head(256),'controls.csv')
    (ROOT/'lock.json').write_text(json.dumps({f:sha(ROOT/f) for f in LOCK},indent=2)+'\n')
    print(q[['tic','sector','amp','score','joint','gate']].to_string(index=False),flush=True)

def late():
    verify()
    rows=[]
    offsets=np.arange(-6.,7.,1.)
    shifted=[]
    for r in pd.read_csv(ROOT/'predictions.csv').itertuples():
        assert hashlib.sha256(name(r.tic,r.sector)[0].read_bytes()).hexdigest()==r.sha256
        t,y,_=light(r,True)
        item=validate(t,y,r)
        rows.append(item)
        if item['status']!='ok':continue
        for kind,values in metrics(t,y,r,offsets).items():
            for offset,rec in zip(offsets,values):
                shifted.append(dict(tic=r.tic,contact=kind,shift=offset,**rec))
    save(pd.DataFrame(shifted),'offsets.csv')
    d=pd.DataFrame(rows)
    save(d,'validation.csv')
    print(d.reindex(columns=['tic','early_gate','outer_joint','inner_joint','passed']).to_string(index=False))
    verify()

if __name__=='__main__':
    if '--late' in sys.argv:late()
    else:early()
