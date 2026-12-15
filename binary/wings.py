"""Audit missing cores and try the usable wings without accepting any flagged pixel."""
from fit import *
def check(r):
    meta,points,stars,p,ok,data,variance=read(r)
    prof=response(points,stars[0],p)
    old=response(points,stars[1],p)
    meta.update(core_initial=prof[ok].sum(),past_initial=old[ok].sum())
    with fits.open(file_for(r)) as h:
        f=h['FLAGS'].data[points[1].astype(int),points[0].astype(int)].astype('i8')
        for b in (0,1,2,7,17,19,21,26,28):
            meta['masked_'+h['FLAGS'].header[f'MSKN{b:04d}'].lower()]=prof[(f&(1<<b))!=0].sum()
    meta.update(accepted=False)
    if r.det>=5 or ok.sum()<110 or min(prof[ok].sum(),old[ok].sum())<.24 or old[ok].sum()<.85:
        return meta
    val=solve(points,stars,p,ok,data,variance)
    meta.update(val)
    meta.update(accepted=bool(val['core']>.25 and val['old_core']>.85 and val['signal_to_noise']>30
                 and max(abs(val['dx']),abs(val['dy']))<.45 and val['robust_scale']<4
                 and .85<val['injection_recovery']<1.15))
    return meta
def main():
    loc=SCR/'wings';loc.mkdir(exist_ok=True)
    q=plan()
    for r in q.itertuples():
        p=loc/(r.key+'.json')
        if not p.exists() and file_for(r).exists():p.write_text(json.dumps(check(r)))
    d=pd.DataFrame([json.loads(f.read_text()) for f in sorted(loc.glob('obs*.json'))])
    print(d.groupby('det').agg({'core_initial':['size','median'],'accepted':'sum',
        'masked_overflow':'median','masked_bloom':'median','masked_dichroic':'median'}).round(3).to_string())
    if len(d)!=len(q):return
    d.to_csv(ROOT/'wings.csv',index=False)
    from spatial import augment,summarize
    table=pd.DataFrame(summarize(augment(d[d.det<5]),'wings'))
    table.to_csv(ROOT/'wing_check.csv',index=False)
    print(table.query('season==-1').round(4).to_string(index=False))
if __name__=='__main__':main()
