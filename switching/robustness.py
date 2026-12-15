"""Audit the fixed predictions with two stricter measurement filters."""
from diagnostics import stats
from levels import *
import visits

def run():
    base=pd.read_csv(ROOT/'early_raw.csv')
    prior=pd.read_csv(ROOT/'predictions.csv',dtype={'name':str}).set_index('field')
    fields=visits.fields()
    records=[]
    for group in range(0,len(fields.field.unique()),4):
        subset=fields.field.unique()[group:group+4]
        if not any(k in subset for k in prior.index):continue
        pos=fields[fields.field.isin(subset)].reset_index(drop=True)
        a,_=visits.scans(pos,'late')
        cuts={'primary':a.good,'tight':(a.good&(np.hypot(a.x,a.y)<1.)&(a.w1rchi2<2)&(a.w2rchi2<2)),
              'quality10':a.good&(a.qual_frame==10)}
        for name,good in cuts.items():
            raw=pd.DataFrame(visits.summarize(a.assign(good=good)))
            d=visits.calibrate(raw,base)
            for field in (k for k in subset if k in prior.index):
                p=prior.loc[field]
                v=d[(d.field==field)&(d.slot==0)].copy()
                t,f,e=arrays(v)
                check=validate(t,f,e,p)
                v['high']=v.f2>(p.lo2+p.hi2)*.5
                s=stats(v)
                r=dict(field=field,cut=name,raw_visits=len(v),**s,
                       high_joint=check.get('high_count'),low_joint=check.get('low_count'),
                       recurs=check.get('recurs'),advantage=check.get('advantage'),
                       mean_distance=check.get('mean_dist2'),consistent=check.get('consistent'))
                if 'd1' in r:
                    changes=[]
                    for i in v.index:
                        w=v.drop(index=i)
                        means=[np.average(g.f1,weights=g.e1**-2) for _,g in w.groupby('high')]
                        if len(means)==2:changes.append(means[1]-means[0])
                    r.update(leave_one_min=min(changes),leave_one_max=max(changes))
                records.append(r)
    table=pd.DataFrame(records)
    table.to_csv(ROOT/'robustness.csv',index=False,float_format='%.11g',lineterminator='\n')
    print(table[['field','cut','raw_visits','high_joint','low_joint','advantage','consistent','d1','leave_one_min','leave_one_max']].round(4).to_string(index=False))
if __name__=='__main__':run()
