"""Retrieve ZTF measurements only after the TESS predictions have been frozen."""
from predict import ROOT,SCR,save,np,pd,hashlib,verify,time
import ground

def test(r):
    result,near=ground.check(r)
    if result['status']=='covered':
        sigma=result['sigma']
        value=result['corrected']
        result['visible']=bool(value>=5*sigma)
        for tag in ['expected','hot_model']:
            expected=r[tag]
            if not np.isfinite(expected):
                continue
            result[tag+'_sn']=expected/sigma
            result[tag+'_deficit']=(expected-value)/sigma
            result[tag+'_testable']=bool(expected>=5*sigma)
            result[tag+'_injected']=bool(value+expected>=5*sigma)
            result[tag+'_missing']=bool(min(expected,expected-value,value+expected)>=5*sigma)
    return result,near

def run():
    verify()
    ground.FOLDER=SCR/'palomar'
    q=pd.read_csv(ROOT/'predictions.csv').set_index('node')
    rows=[]
    controls=[]
    for node,r in q.iterrows():
        a,stars=test(r)
        rows.append(dict(node=node,**a))
        controls.extend(dict(node=node,**s) for s in stars)
        print(node,a['status'],len(stars),flush=True)
    d=pd.DataFrame(rows)
    if 'oid' in d:
        d['oid']=pd.array([v.get('oid') for v in rows],dtype='Int64')
    save(d,'validation.csv')
    save(pd.DataFrame(controls),'comparisons.csv')
    hashes=[dict(file=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
            for p in sorted(ground.FOLDER.glob('*.csv'))]
    save(pd.DataFrame(hashes),'ground_files.csv')
    if len(d):
        print(d.status.value_counts().to_string())
        print({k:int(d[k].eq(True).sum()) for k in d if k.endswith(('testable','visible','missing'))})
    verify()

if __name__=='__main__': run()
