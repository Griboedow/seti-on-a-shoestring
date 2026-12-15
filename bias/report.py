"""Summaries of the paired audit without altering the frozen selection."""
from filters import HERE,RELAY,KEY,np,pd
from audit import verify_inputs,write
from scipy.stats import spearmanr
import sys


def directions(split):
    a = pd.read_csv(HERE/f'{split}.csv')
    d = a[a.eligible].copy()
    d['change'] = d.line_z-d.median_z
    d['abs_change'] = abs(d.change)
    d['reversed'] = d.median_z*d.line_z<0
    d['moved'] = d.abs_change>=1.
    d['above'] = d.change>=1.
    d['below'] = d.change<=-1.
    d['was'] = d.median_rank<=.05
    d['now'] = d.line_rank<=.05
    d['both'] = d.was&d.now
    rows = []
    for label,q in [('all',d),('one_or_more',d[d.shift2>0])]:
        r = dict(split=split,group=label,n=len(q),hosts=q.kic.nunique(),
                 spearman=spearmanr(q.line_z,q.median_z).statistic,
                 change_median=q.change.median(),absolute_median=q.abs_change.median(),
                 absolute_p90=q.abs_change.quantile(.9),reversed=q.reversed.sum(),
                 moved=q.moved.sum(),up=q.above.sum(),down=q.below.sum(),was=q.was.sum(),
                 now=q.now.sum(),both=q.both.sum(),median_shift2=q.shift2.median(),
                 rho_shift2_abschange=spearmanr(q.shift2,q.abs_change).statistic)
        for field in ['direct','contrast']:
            x = q['ramp_'+field]
            r[field+'_pos'] = (x>1.e-10).sum()
            r[field+'_neg'] = (x< -1.e-10).sum()
            r[field+'_zero'] = (abs(x)<=1.e-10).sum()
            r[field+'_abs_median'] = abs(x).median()
            r[field+'_abs_p90'] = abs(x).quantile(.90)
        rows.append(r)
    return a,d,pd.DataFrame(rows)


def cadence_summary(split):
    cad = pd.read_csv(HERE/f'{split}_cadences.csv')
    rows,signs = [],[]
    for sample,group in cad.groupby('sample'):
        t = group[group.n>0]
        n = t.n.sum()
        shifts = (t.plus2+t.minus2)/t.n
        rows.append(dict(split=split,sample=sample,n=n,stars=len(t),altered=t.altered.sum()/n,
            shift2=(t.plus2+t.minus2).sum()/n,positive2=t.plus2.sum()/n,negative2=t.minus2.sum()/n,
            shift2_host_p25=shifts.quantile(.25),shift2_host_p50=shifts.median(),shift2_host_p75=shifts.quantile(.75),
            has_slope=t.has_slope.sum(),pred_up=t.up_n.sum(),pred_down=t.down_n.sum(),
            pred_fraction=(t.up_n.sum()+t.down_n.sum())/t.has_slope.sum()))
        for side in ['up','down']:
            for kind in ['delta','bridge']:
                col = side+'_'+kind
                v = t[t[col+'_n']>0]
                count,agree,null = [v[col+'_'+s] for s in ['n','agree','null']]
                value = v[col+'_median']
                signs.append(dict(split=split,sample=sample,side=side,comparison=kind,
                    n=count.sum(),stars=len(v),agree=agree.sum()/count.sum(),null=null.sum()/count.sum(),
                    mean_host_agree=(agree/count).mean(),mean_host_null=(null/count).mean(),
                    hosts_above_null=(agree>null).sum(),hosts_below_null=(agree<null).sum(),
                    median_host_p25=value.quantile(.25),median_host_p50=value.median(),
                    median_host_p75=value.quantile(.75)))
    return cad,pd.DataFrame(rows),pd.DataFrame(signs)


def conditions(split,d,cad):
    # Descriptive only. Give all hosts equal weight even for rich systems.
    v = d.groupby('kic').agg(median_abs=('abs_change','median'),reversed=('reversed','mean'),
             moved=('moved','mean'),median_shift2=('shift2','median'))
    g = cad[cad['sample']=='other'].set_index('kic')
    v['strong_slope'] = (g.up_n+g.down_n)/g.has_slope
    v = v.dropna().reset_index().sort_values(['strong_slope','kic'])
    rows = []
    for label,z in [('all',v),*zip(['lower','middle','upper'],[v.iloc[i] for i in np.array_split(np.arange(len(v)),3)])]:
        rows.append(dict(split=split,third=label,hosts=len(z),min_pred=z.strong_slope.min(),
                         median_pred=z.strong_slope.median(),max_pred=z.strong_slope.max(),
                         median_shift2=z.median_shift2.median(),median_abs=z.median_abs.median(),
                         mean_reversed=z.reversed.mean(),mean_moved=z.moved.mean(),
                         rho_pred_abs=spearmanr(z.strong_slope,z.median_abs).statistic))
    return pd.DataFrame(rows)


def frozen(split,a,d):
    ten = pd.read_csv(RELAY/'predictions.csv')[KEY+['source','receiver']]
    t = ten.merge(a,on=KEY,how='left',validate='one_to_one')
    assert len(t)==10
    for method in ['median','line']:
        order = d.sort_values([method+'_z']+KEY,ascending=[False,True,True,True])
        order = order[KEY].copy()
        order[method+'_order'] = np.arange(1,len(order)+1)
        best = order.drop_duplicates('kic')[KEY].copy()
        best[method+'_host_order'] = np.arange(1,len(best)+1)
        t = t.merge(order,on=KEY,how='left',validate='one_to_one')
        t = t.merge(best,on='kic',how='left',suffixes=('','_best'),validate='one_to_one')
        winner = (t.src==t.src_best)&(t.dst==t.dst_best)
        t[method+'_best'] = winner
        t[method+'_top10'] = winner&(t[method+'_host_order']<=10)
        t = t.drop(columns=['src_best','dst_best'])
        if split=='late':
            t[method+'_passes'] = (t.eligible&(t[method+'_rank']<=.005)&(t[method+'_score']>0)&
                                    (t[method+'_direct']>0)&(t[method+'_positive']>=4))
    if split=='early':
        assert t.median_top10.all() and t.median_host_order.to_list()==list(range(1,11))
    else:
        orig = pd.read_csv(RELAY/'checked.csv')
        assert np.array_equal(t[KEY].values,orig[KEY].values)
        assert np.array_equal(t.median_passes,orig.passes)
    t.insert(0,'split',split)
    return t


def run(splits):
    verify_inputs()
    bundles = {'scores':[],'frequencies':[],'signs':[],'conditions':[],'frozen':[]}
    for split in splits:
        a,d,summary = directions(split)
        cad,counts,signs = cadence_summary(split)
        for label,table in zip(bundles,[summary,counts,signs,conditions(split,d,cad),frozen(split,a,d)]):
            bundles[label].append(table)
    for label,items in bundles.items():
        result = pd.concat(items,ignore_index=True)
        write(result,label+'.csv')
        if label=='frozen':
            result = result[['split','kic','median_z','line_z','median_rank','line_rank','line_best','line_top10']]
        print(label)
        print(result.round(5).to_string(index=False),flush=True)


if __name__=='__main__':
    run(['early'] if '--early' in sys.argv else ['early','late'])
