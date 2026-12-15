"""Separate acquisition on W3 A from measurement of all forecasts and controls."""
from hashlib import sha256
import sys
import json
from pathlib import Path
import numpy as np
from capture import HERE, OLD, FIELDS, STAGES, geometry, pilot, data, store, write
from receiver import RECEIVERS, forecast, calibration, inspect

PLAN = ['intake.md','protocol.md','capture.py','receiver.py','study.py',
        '../maser_targets/source.py','../polarization_angle/files.csv',
        *[f'../polarization_angle/{s}_{f}_ranges.csv' for s in STAGES for f in FIELDS]]
LOCK = PLAN+['A_W3.npz','pilot.csv','forecast.json']


def pin(path,files,create=False):
    sig = {}
    for key in files:
        b = (HERE/key).read_bytes()
        sig[key] = sha256(b if key.endswith('.npz') else b.replace(b'\r\n',b'\n')).hexdigest()
    f = HERE/path
    if create and not f.exists():
        f.write_text(json.dumps(sig,indent=2)+'\n',encoding='utf8',newline='\n')
    assert json.loads(f.read_text())==sig


def train(offline=True):
    pin('plan.json',PLAN,True)
    early = store('A','W3',offline)
    write('pilot.csv',pilot(early))
    choices = [forecast(early['cross'][:,0],m) for m in RECEIVERS]
    dest = HERE/'forecast.json'
    if not dest.exists():
        dest.write_text(json.dumps(choices,indent=2)+'\n',encoding='utf8',newline='\n')
    assert json.loads(dest.read_text())==choices
    pin('lock.json',LOCK,True)
    print(choices)


def inputs():
    data_in,audit = {},[]
    for s in STAGES:
        target,control = [data(s,f) for f in FIELDS]
        data_in[s] = [target['cross'][:,0],target['cross'][:,1],control['cross'][:,0]]
        audit.extend(geometry(s,f,v) for f,v in zip(FIELDS,(target,control)))
    return data_in,audit


def results():
    pin('plan.json',PLAN)
    pin('lock.json',LOCK)
    models = json.loads((HERE/'forecast.json').read_text())
    src,audit = inputs()
    zeros = [calibration(c) for c in src['A']]
    qualified = {r['stage']:r['qualified'] for r in audit if r['field']=='W3'}
    scores,detail,angles = [],[],[]
    for model in models:
        for s in STAGES:
            row,d,a = inspect(s,model,src[s],zeros,qualified[s])
            scores.append(row)
            detail.extend(dict(stage=s,method=model['method'],**v) for v in d)
            angles.extend(dict(stage=s,method=model['method'],cell=j,first_deg=x,second_deg=y)
                          for j,(x,y) in enumerate(np.rad2deg(a)))
    return dict(geometry=audit,scores=scores,directions=detail,angles=angles)


def validate(offline=True):
    pin('lock.json',LOCK)
    for s in STAGES:
        for f in FIELDS:
            if (s,f)!=('A','W3'):
                store(s,f,offline)
    for name,rows in results().items():
        write(name+'.csv',rows)
        if name=='scores':
            for r in rows:
                print(r['method'],r['stage'],r['n'],r['same'],r['one'],r['two'],r['passed'],flush=True)


if __name__=='__main__':
    if sys.argv[1] not in ('train','validate'):
        raise SystemExit('Choose train or validate')
    (train if sys.argv[1]=='train' else validate)('--fetch' not in sys.argv)
