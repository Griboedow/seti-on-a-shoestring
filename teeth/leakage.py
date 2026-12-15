"""Test reference-to-star predictions in all published HD 75289 commissioning spectra."""
import time
from calibrate import *

URLS=['HARPS.2015-04-'+x+'.tar' for x in ('09T02:37:07.382','09T02:45:08.416',
     '10T03:45:45.461','10T03:54:06.694','11T00:43:03.948','11T00:48:55.692',
     '11T02:03:39.112','11T02:09:31.696','12T02:19:15.302','12T02:25:07.357')]

def obtain(i,name):
    url=URL.rsplit('/',1)[0]+'/'+name
    path=SCR/{0:'HD75289.tar',2:'HD75289-2.tar'}.get(i,name.replace(':','-'))
    if not path.exists():
        for attempt in range(4):
            try:
                r=requests.get(url,timeout=120)
                r.raise_for_status()
                assert len(r.content)>2000000
                read_fibres(r.content)
                path.write_bytes(r.content)
                break
            except (requests.RequestException,AssertionError,tarfile.ReadError):
                if attempt==3:raise
                time.sleep(3*(attempt+1))
    raw=path.read_bytes()
    return read_fibres(raw),dict(file=name,url=url,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())

def run():
    old=pd.read_csv(ROOT/'calibration.csv')
    init=old[(old.series=='laser')&old.reference].set_index('night')
    rows=[]
    files=[]
    for i,name in enumerate(URLS):
        f,m=obtain(i,name)
        files.append(m)
        for key,(w,a,_) in f.items():
            for b,ix in enumerate(GROUP):
                m[f'coverage_{key}_{b}']=np.isfinite(np.interp(WAVE[ix],w,a)).mean()
        if min(value for key,value in m.items() if key.startswith('coverage_'))<=.30:
            print(i,name,'no valid reference',flush=True)
            continue
        w,a,_=f['B']
        laser,scale=stacked([(np.stack(list(transforms(w,a))),0.)])
        sel,phi=peaks(laser)
        k=sel[0]
        other=init.loc[2 if i<2 else 1]
        w,a,v=f['A']
        aa=np.stack(list(transforms(w,a)))
        assert np.isclose(M/Q[k],25 if i<2 else 18,atol=.002)
        for frame,vel in [('local',v),('raw',0.),('reversed',-v)]:
            z,g=stacked([(aa,vel)])
            for clock,j,ph in [('current',k,phi[k]),('alternate',int(other.q)-Q[0],other.fixed_phase)]:
                both=project(z,ph)
                weak=np.min(both,axis=0)
                rank=int((weak>=weak[j]).sum())
                x,y=both[:,j]
                u,b=(both[:,k]*g[:,k]/abs(laser[:,k]*scale[:,k])) if clock=='current' else (np.nan,np.nan)
                rows.append(dict(file=name,reserved=i not in (0,2),frame=frame,velocity=vel,
                    setting=clock,q=Q[j],spacing_GHz=M/Q[j],fixed_phase=ph,blue=x,red=y,
                    minimum=weak[j],rank=rank,p_delay=rank/len(Q),blue_ratio=u,red_ratio=b))
                if frame=='local' and clock=='current':print(i,name,Q[k],round(x,3),round(y,3),rank,flush=True)
    table=pd.DataFrame(rows)
    table.to_csv(ROOT/'leakage.csv',index=False)
    pd.DataFrame(files).to_csv(ROOT/'laser_files.csv',index=False)
    d=table[table.reserved]
    for (frame,key),g in d.groupby(['frame','setting']):
        print(frame,key,'both positive',sum(g.minimum>0),'both above 2',sum(g.minimum>=2))
if __name__=='__main__':run()
