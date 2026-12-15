"""Separate acquisition from held-out reduction and transfer tests."""
import json
from hashlib import sha256
import sys
import numpy as np
from voltage import HERE,FILES,table
from reduction import extract
from receiver import evaluate

INPUTS=['acquisition.md','protocol.md','voltage.py','reduction.py','receiver.py','study.py',
        'files.csv','ranges.csv','11A.npz']

def hashes():
    return {f:sha256((HERE/f).read_bytes()).hexdigest() for f in INPUTS}

def run(key,width):
    meta,on,off=extract(key)
    row,samples,signs=evaluate(on,meta,width,1830+list(FILES).index(key),off)
    dest=HERE/(key+'.npz')
    if not dest.exists():
        np.savez_compressed(dest,on=on,samples=samples,signs=signs)
    with np.load(dest) as f:
        np.testing.assert_allclose(f['on'],on,atol=1e-7)
        np.testing.assert_allclose(f['samples'],samples,atol=1e-7)
        np.testing.assert_array_equal(f['signs'],signs)
    print(key,'bands',meta['first'],meta['second'],'power z',round(meta['z_A'],2),round(meta['z_B'],2),
          'clock',row['width'],row['free_A'],row['free_B'],'score',round(row['Z_A'],2),round(row['Z_B'],2),
          'passes',row['passes'],flush=True)
    return meta,row

def lock():
    meta,row=run('11A',None)
    obj=dict(sha256=hashes(),meta=meta,forecast=row)
    dest=HERE/'lock.json'
    if not dest.exists():
        dest.write_text(json.dumps(obj,indent=2)+'\n',encoding='UTF-8',newline='\n')
    assert json.loads(dest.read_text())==obj

def locked():
    obj=json.loads((HERE/'lock.json').read_text())
    assert hashes()==obj['sha256']
    return obj

def validate():
    obj=locked()
    meta=[obj['meta']]
    rows=[obj['forecast']]
    for key in list(FILES)[1:]:
        data,result=run(key,rows[0]['width'])
        meta.append(data)
        rows.append(result)
    table('profiles.csv',meta)
    table('scores.csv',rows)

if __name__=='__main__':
    if sys.argv[1:]==['train']:
        lock()
    elif sys.argv[1:]==['validate']:
        validate()
    else:
        sys.exit('Use study.py train or study.py validate')
