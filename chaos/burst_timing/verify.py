"""Offline checks for the timing searches, nulls and representative injection runs."""
import hashlib
import numpy as np
from catalogue import load_groups,read,SETS,DAY
from receiver import sample,BANK,metrics,nulls,tails,decision
from study import locked
import revision
import replay
import new_trials
import symbols

def compare(result,saved):
    for k,v in result.items():
        if isinstance(v,(float,np.floating)):
            np.testing.assert_allclose(v,float(saved[k]),rtol=1e-8,atol=1e-8,err_msg=k)
        elif v is None:
            assert saved[k] in ('',None)
        else:
            assert str(v)==str(saved[k]),(k,v,saved[k])

def counts():
    records=read('sessions.csv')
    assert len(records)==92
    assert sum(int(r['events']) for r in records)==3056
    nrt=[r for r in records if r['site']=='NRT']
    assert len(nrt)==68 and sum(int(r['ambiguous']) for r in nrt)==15
    assert sum(int(r['duplicates']) for r in nrt)==6
    assert sum(int(r['duplicates'])+int(r['ambiguous'])>0 for r in nrt)==15
    totals=[]
    for part,groups in load_groups().items():
        totals.append((part,sum(len(t) for _,t in groups),sample(groups).n))
    assert totals==[('F1',472,317),('F2',604,447),('N',296,138),('G',437,313),('E1',262,174),('E2',580,348)]
    def stamp(r):
        return np.fromstring(r['offsets_ns'],dtype='int64',sep=' ')+int(r['start_ns'])
    dist=min(np.min(abs(stamp(a)[:,None]-stamp(b))) for a in nrt if int(a['events'])
             for b in records if b['site']=='FAST' and b['day']==a['day'])
    assert dist>15000*10**9
    # Deliberately break a train once and skip a short invalid gap.
    toy=sample([(1,np.array([0,2,4,4.2,6.2,200,202,204]))])
    assert toy.n==2 and np.allclose(toy.coordinates(),-np.log(2))
    assert sample([(1,np.array([0.,.01,.02,3.,5.]))]).n==1

def independent_fit(s,models,harmonic):
    # Recompute the discovery bank by direct complex exponentiation.
    for model in models:
        x=s.coordinates(model['k'])
        step=np.exp((2j*np.pi*harmonic)*BANK[:,None]*x).mean(1)
        j=np.argmax(abs(step))
        assert model['f']==BANK[j]
        np.testing.assert_allclose(abs(step[j]),model['amplitude'],atol=1e-10)
        np.testing.assert_allclose(step[j]/abs(step[j]),np.exp(2j*np.pi*harmonic*model['phase']),atol=1e-10)
        if harmonic==3:
            comp,_=revision.components(model['f']*x-model['phase'])
            assert np.argmin(comp)==2

def sky():
    fits=locked()
    data=load_groups()
    rows={r['part']:r for r in read('validation.csv')}
    controls=read('controls.csv')
    assert len(controls)==999
    for j,(source,(first,*later)) in enumerate(SETS.items()):
        models=fits[source]['models']
        early=sample(data[first])
        independent_fit(early,models,2)
        compare(metrics(early,models),fits[source]['discovery'])
        for k,part in enumerate(later):
            s=sample(data[part])
            row=metrics(s,models)
            sims=nulls(s,models[0],np.random.default_rng(9542+20*j+k))
            for key,vals in zip(('shuffle','cell'),sims):
                np.testing.assert_allclose(vals,[float(r[part+'_'+key]) for r in controls],atol=6e-9)
            p,q=tails(row['score'],sims)
            compare(dict(**row,shuffle=p,cell=q,passes=decision(row,(p,q))),rows[part])
            assert not decision(row,(p,q))
    for row in read('checks.csv'):
        tag=row['part']
        source=next(source for source,sets in SETS.items() if tag in sets)
        groups=load_groups(row['inclusive']=='True')[tag]
        s=sample(groups,float(row['merge_s']),float(row['max_s']))
        compare(metrics(s,fits[source]['models']),row)
    revised=revision.checked()
    all_times=np.concatenate([int(r['day'])*DAY+int(r['start_ns'])+np.fromstring(r['offsets_ns'],dtype='<i8',sep=' ')
                              for r in read('archive.csv')])
    assert len(all_times)==1652 and (np.diff(all_times)>0).all()
    assert hashlib.sha256(all_times.astype('<i8').tobytes()).hexdigest()==revised['integer_ns_hash']
    third=revision.extra()
    independent_fit(sample(third['L1']),revised['models'],3)
    for j,row in enumerate(read('archival_check.csv'),1):
        result=revision.assess(sample(third[row['part']]),revised['models'],np.random.default_rng(773+j),True)
        compare(result,row)
        assert not result['passes']

def simulated():
    first=read('trials.csv')
    other=read('revision_trials.csv')
    for records,targets,arms,n,summarize,name in [
            (first,SETS,replay.CONDITIONS,40,replay.summarize,'sensitivity.csv'),
            (other,new_trials.SOURCES,new_trials.ARMS,20,new_trials.summarize,'revision_sensitivity.csv')]:
        assert [(r['source'],r['arm'],int(r['trial'])) for r in records]==[
            (src,arm,i) for src in targets for arm in arms for i in range(n)]
        for a,b in zip(summarize(records),read(name),strict=True):
            compare(a,b)
    aliases=[r for r in first if r['arm']=='one_slot']
    assert len(aliases)==80 and all(r['passes']=='True' and float(r['selected'])==12 for r in aliases)
    negative=[r for r in other if r['arm'] in new_trials.ARMS[5:]]
    assert len(negative)==480 and all(r['passes']=='False' for r in negative)
    assert sum(r['passes']=='True' and r['arm']=='allowed' for r in other)==60
    # Match representative synthetic runs, including aliases and missing events.
    for rows,conditions,runner in [(first,('one_slot','bounded','loss20'),replay.trial),
                                  (other,('one_slot','allowed','loss20'),new_trials.run)]:
        for r in rows:
            if r['arm'] in conditions and r['trial']=='0':
                compare(runner((r['source'],r['arm'],0)),r)
    for r in read('symbols.csv'):
        n,a,e,u,c,w=[int(r[k]) for k in ('sent','eligible','erased','unaligned_outputs','correct','wrong')]
        assert n>=a==e+u+c+w
        compare(dict(aligned_fraction_sent=round(c/n,5),aligned_fraction_output=round(c/(a-e),5)),r)
    trial=next(r for r in other if r['arm']=='loss20')
    assert symbols.audit(trial)[1]==int(trial['pairs_A'])+int(trial['pairs_B'])

if __name__=='__main__':
    counts()
    sky()
    simulated()
    print('OK | 3,056 new records, 1,107 validation pairs | 509 archival validation pairs | 1,980 replays')
