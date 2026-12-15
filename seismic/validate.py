"""Open AllWISE only after the giants' names and lower bounds have been fixed."""
from archive import np,pd,ROOT,SCR,fetch,manifest
from energy import F0
from screen import fingerprint,save,json

QUERY="""SELECT x.source_id AS dr3_source_id, x.allwise_oid AS source_id,
 x.angular_distance, x.number_of_neighbours, x.number_of_mates,
 w.designation, w.w3mpro, w.w3mpro_error, w.w4mpro, w.w4mpro_error,
 w.ph_qual, w.cc_flags, w.ext_flag
 FROM gaiadr3.allwise_best_neighbour AS x
 JOIN gaiadr1.allwise_original_valid AS w ON w.allwise_oid=x.allwise_oid
 WHERE x.source_id IN ({})"""

def verify():
    assert fingerprint()==json.loads((ROOT/'lock.json').read_text())
    d=pd.read_csv(SCR/'screen.csv')
    s=pd.read_csv(ROOT/'selection.csv')
    p=pd.read_csv(ROOT/'predictions.csv')
    assert d.source_id.equals(s.source_id) and d.selected.equals(s.selected)
    test=d[d.selected].set_index('source_id').loc[p.source_id]
    assert len(test)==d.selected.sum()
    for col in ['min_w3','min_w4','min_sum','star_w3','star_w4','KIC','dr3_source_id']:
        np.testing.assert_allclose(test[col],p[col],rtol=1.e-9)
    return d

def interpret(d):
    clean=(d.ext_flag==0)&(d.number_of_neighbours==1)&(d.number_of_mates==0)
    for j in [3,4]:
        f=d[f'w{j}mpro']
        e=d[f'w{j}mpro_error']
        q=d.ph_qual.str[j-1]
        ok=clean&(d.cc_flags.str[j-1]=='0')&(f>3)&(q.isin(list('ABC'))&e.notna()|(q=='U'))
        d[f'q{j}']=q
        d[f'f{j}']=(F0[j]*10.**(-.4*f)).where(ok)
        d[f'up{j}']=d[f'f{j}']*np.where(q=='U',1.,10.**(1.2*e))
        d[f'factor{j}']=d[f'f{j}']/d[f'star_w{j}']
        d[f'high{j}']=ok&q.isin(['A','B'])&(d[f'factor{j}']>=1.5)
    d['both']=d.up3.notna()&d.up4.notna()
    d['below']=((d.up3<d.min_w3)|(d.up4<d.min_w4)|
                (d.up3+d.up4<d.min_sum))
    d['flag']=d.selected&d.high3&d.high4&~d.below
    return d

def run():
    a=verify()
    w=fetch(a.dr3_source_id,QUERY,'wise').rename(columns={'source_id':'allwise_oid'})
    manifest(('wise',),'wise_inputs.csv')
    d=interpret(a.merge(w,how='left',on='dr3_source_id',validate='one_to_one'))
    d.to_csv(SCR/'joint.csv',index=False)
    cols='KIC source_id designation q3 q4 f3 f4 up3 up4 min_w3 min_w4 min_sum factor3 factor4 high3 high4 both below flag'.split()
    save(d.loc[d.selected,cols],'validation.csv')
    results=[]
    for group,mask in [('dim',d.selected),('bright',d.opposite),('all',d.KIC.notna())]:
        x=d[mask]
        results.append(dict(sample=group,n=len(x),valid3=x.up3.notna().sum(),
             valid4=x.up4.notna().sum(),both=x.both.sum(),both_bright=(x.high3&x.high4).sum(),
             below_bound=x.below.sum() if group=='dim' else None,
             flagged=x.flag.sum() if group=='dim' else None))
    save(pd.DataFrame(results),'summary.csv')
    print(pd.DataFrame(results).to_string(index=False))
    print(d[d.selected&~d.below][cols].head(10).to_string(index=False))
    verify()
if __name__=='__main__':run()
