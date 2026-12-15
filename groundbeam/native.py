"""Compare both deliveries at the two highest predicted ground exposures."""
from distribution import setup,mirror,ground,SCR,save,hashlib,pd,np
from ground import check as query_native

def run():
    p=setup()
    ground.FOLDER=SCR/'palomar'
    rows=[]
    for node,r in p.iloc[:2].iterrows():
        a,b=mirror.check(r)
        x,y=query_native(r)
        assert a['status']==x['status']
        left={v['oid']:v for v in [a]+b}
        right={v['oid']:v for v in [x]+y}
        assert set(left)==set(right)
        for oid in left:
            u,v=left[oid],right[oid]
            assert u['n']==v['n']
            rows.append(dict(node=node,oid=oid,target=oid==a['oid'],n=u['n'],
                             mirror=u['excess'],native=v['excess'],difference=u['excess']-v['excess'],
                             event_mag=u['mag']-v['mag'],baseline_mag=u['ref_mag']-v['ref_mag']))
        print(node,len(left),a['status'])
    d=pd.DataFrame(rows)
    print(d[['difference','event_mag','baseline_mag']].abs().max())
    save(d,'native.csv')
    files=[dict(file=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest())
           for f in sorted(ground.FOLDER.glob('*.csv')) if int(f.stem.split('-')[0]) in set(p.index[:2])]
    save(pd.DataFrame(files),'native_files.csv')

if __name__=='__main__': run()
