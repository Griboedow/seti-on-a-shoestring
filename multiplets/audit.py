"""Follow the same two lines through three visits and check all other directions."""
from search import ROOT,load,nearest
import pandas as pd,numpy as np
from scipy.stats import binomtest
def main():
    m,a=load()
    x=pd.read_csv(ROOT/'matches.csv')
    stat=[]
    for flag in [False,True]:
        y=x[x.reverse==flag].copy()
        fields=[]
        for on in [True,False]:
            d=y[y.on==on]
            z=d.merge(d,left_on=['row_c','row_d'],right_on=['row_a','row_b'],suffixes=('_1','_2'))
            z=z[(z.scan1_1!=z.scan2_2)&(z.run_1==z.run_2)]
            fields.append(set(zip(d.run,d.name)))
            stat.append(dict(primary=on,reverse=flag,paired_visits=len(fields[-1]),triples=len(z),triple_fields=z.name_1.nunique(),triple_visits=z.groupby(['run_1','name_1']).ngroups))
            if not len(z):continue
            summary=z.groupby(['name_1','run_1']).agg(pairs=('row_a_1','size'),first_lo=('hz_a_1','min'),first_hi=('hz_a_1','max'),second_lo=('hz_b_1','min'),second_hi=('hz_b_1','max'))
            tag=('primary' if on else 'control')+('_reverse' if flag else '')
            summary.to_csv(ROOT/f'{tag}_fields.csv')
            if not on or flag:continue
            # A count in the same receiver frequency interval elsewhere is a
            # warning, not proof of identity. Include zero drifts and weak lines.
            off=np.sort(np.concatenate([a[0,s.start:s.stop] for s in m[~m.on].itertuples()]))
            def exposure(f,radius):
                return np.searchsorted(off,f+radius,side='right')-np.searchsorted(off,f-radius)
            for name in ['a','b']:
                fr=z[f'hz_{name}_1'].to_numpy()
                z[f'{name}_off_dist']=nearest(off,fr)
                for radius in [600,5000,50000]:
                    z[f'{name}_off_{radius}']=exposure(fr,radius)
            z['off_sum']=z.a_off_5000+z.b_off_5000
            z['min_gap']=np.minimum(z.a_off_dist,z.b_off_dist)
            z=z.sort_values(['off_sum','min_gap'],ascending=[True,False])
            z.to_csv(ROOT/'primary_triplets.csv',index=False)
            print(z[['name_1','hz_a_1','hz_b_1','min_gap','off_sum']].head().to_string(index=False))
            print('empty within 600, 5k, 50k',[(z.min_gap>t).sum() for t in (600,5000,50000)])
        a_only=len(fields[0]-fields[1]);b_only=len(fields[1]-fields[0])
        print(flag,'both',len(fields[0]&fields[1]),'primary-only',a_only,'reference-only',b_only,'descriptive p',binomtest(a_only,a_only+b_only,.5,alternative='greater').pvalue)
    print(stat)
    pd.DataFrame(stat).to_csv(ROOT/'groups.csv',index=False)
if __name__=='__main__':main()

