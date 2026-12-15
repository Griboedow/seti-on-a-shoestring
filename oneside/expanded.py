"""Descriptive attrition among all training threshold crossings, after the twelve tests."""
from check import check,read,save,pd,summarize
from prepare import ROOT

def run():
    check()
    a,b=read(False),read(True)
    assert a.merge(b,on=['source_id','visit']).empty
    t=pd.read_csv(ROOT/'training.csv')
    h=summarize(b)
    print(len(t),len(h),len(set(t.source_id)&set(h.source_id)))
    q=t[t.gate].merge(h,on='source_id',how='left',suffixes=['','_v'])
    q['delta']=(q.phase_v-q.phase+.5)%1.-.5
    q['agrees']=q.gate_v.eq(True)&(q.sign==q.sign_v)
    q['phase_match']=q.agrees&(q.delta.abs()<=.10)
    print(len(q),q.phase_v.count(),q.gate_v.eq(True).sum(),q.agrees.sum(),q.phase_match.sum())
    cols='source_id change amplitude phase change_v amplitude_v phase_v gate_v delta agrees phase_match'.split()
    save(q[cols],'expanded.csv')

if __name__=='__main__': run()
