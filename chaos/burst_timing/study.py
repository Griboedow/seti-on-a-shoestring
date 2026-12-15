"""Run train first. Validate refuses to run against changed inputs or receiver code."""
from hashlib import sha256
import json
import sys
import numpy as np
from catalogue import HERE, SETS, table, read, load_groups
from receiver import sample, train, metrics, nulls, tails, decision

BIND=('protocol.md','replay_plan.md','catalogue.py','receiver.py','study.py','replay.py',
      'sources.csv','sessions.csv')

def digest():
    return {f:sha256((HERE/f).read_bytes()).hexdigest() for f in BIND}

def lock():
    groups=load_groups()
    chosen={}
    for source,(tag,*_) in SETS.items():
        s=sample(groups[tag])
        m=train(s)
        chosen[source]=dict(part=tag,models=m,discovery=metrics(s,m))
    obj=dict(sha256=digest(),fits=chosen)
    (HERE/'lock.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='UTF-8')
    return obj

def locked():
    obj=json.loads((HERE/'lock.json').read_text(encoding='UTF-8'))
    assert digest()==obj['sha256'], 'Inputs or code changed, review before regenerating the lock'
    return obj['fits']

def validate():
    fits=locked()
    groups=load_groups()
    inclusive=load_groups(True)
    rows=[]
    checks=[]
    ctrl={}
    for j,(source,(early,*later)) in enumerate(SETS.items()):
        models=fits[source]['models']
        for k,tag in enumerate(later):
            s=sample(groups[tag])
            row=metrics(s,models)
            sims=nulls(s,models[0],np.random.default_rng(9542+20*j+k))
            p,q=tails(row['score'],sims)
            for name,sim in zip(('shuffle','cell'),sims):
                ctrl[tag+'_'+name]=sim
            rows.append(dict(source=source,part=tag,**row,shuffle=p,cell=q,passes=decision(row,(p,q))))
            for merge,maximum,all_windows in [(0,180,False),(.03,180,False),(.3,180,False),(.1,60,False),(.1,180,True)]:
                if all_windows and tag!='N':
                    continue
                other=sample((inclusive if all_windows else groups)[tag],merge,maximum)
                checks.append(dict(part=tag,merge_s=merge,max_s=maximum,inclusive=all_windows,**metrics(other,models)))
    table('validation.csv',rows)
    table('checks.csv',checks)
    table('controls.csv',[{key:round(v[i],8) for key,v in ctrl.items()} for i in range(999)])
    return rows

if __name__=='__main__':
    if sys.argv[1:] == ['train']:
        print(lock()['fits'])
    elif sys.argv[1:] == ['validate']:
        print(validate())
    else:
        sys.exit('Use study.py train or study.py validate')
