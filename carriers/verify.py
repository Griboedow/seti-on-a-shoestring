"""Consistency tests for the frozen selection, Doppler sign and recovery code."""
import json
import numpy as np
import pandas as pd
from catalogue import NET, ROOT, digest
from ephemeris import ORBITS, SCANS, C, REFERENCE, time_grid, orbit, samples, GM_sun, M_earth, M_sun
from archive import Archive, Hits, nearest, mode, CHANNEL
from search import ACTIVE, Templates, find_matches, MIN_MODELS
from injections import closest


def verify():
    catalogue=json.loads((ROOT/'catalogue.json').read_text())
    assert digest(NET/'scans.csv')==catalogue['scans_sha256']
    assert len(ACTIVE)==7 and ACTIVE.planet.nunique()==5 and ACTIVE.bins.sum()==360
    snap=Archive()
    grid=pd.read_csv(ROOT/'grid.csv')
    report=[]
    for ix,r in ACTIVE.iterrows():
        t=Templates(r)
        recorded=SCANS.iloc[list(t.on)]
        earth_error=np.max(abs(t.rest-recorded.aobs.to_numpy()*1e3*REFERENCE/C))
        assert earth_error<.001
        assert np.all(np.diff(recorded.mjd)>0)
        check=dict(visit=int(ix),earth_minus_old_max=float(earth_error))
        if r.planet=='TOI-260 b':
            # For a circular orbit the projected velocity is -K sin(phase).
            epoch,p,mass,inc,e,w=samples(t.target)
            assert np.all(e==0)
            mp=ORBITS.pl_bmasse.iloc[t.target]*M_earth.value/M_sun.value
            K=(GM_sun.value*(mass+mp)*2*np.pi/(p*86400))**(1/3)*np.sin(inc)*mass/(mass+mp)
            bjd,_=time_grid(t.target,t.on)
            expected=-K*np.sin(2*np.pi*(bjd[None,:,:]-epoch)/p)
            logs,earth=orbit(t.target,t.on)
            measured=-np.expm1(-(logs-earth[None,:,:]))*C
            check['max_circular_velocity_error_ms']=float(np.max(abs(measured-expected)))
            assert check['max_circular_velocity_error_ms']<.0001
        off=[snap.scan(i) for i in t.off]
        raw=[snap.scan(i) for i in t.on]
        branch=int(mode(raw[0].d[:1])[0])
        lut=np.sort(grid.loc[grid['mode']==branch,'slope'].values)
        found=attempted=0
        for center in sorted(set([t.bins[2],t.bins[len(t.bins)//2],t.bins[-1]])):
            f0=center*1.e6+138417
            k=f0/REFERENCE
            ids=np.where((t.lo<=k)&(t.hi>=k))[0]
            # Insert real test rows beside all real hits in a 20 kHz slice,
            # then compare full rediscovery with the vectorized identity test.
            for model in ids[np.linspace(0,len(ids)-1,12).astype(int)]:
                attempted+=1
                f0+=12341
                k=f0/REFERENCE
                f=np.rint(np.rint(k*(REFERENCE+t.shift[model,:3])/CHANNEL[branch])*CHANNEL[branch])
                d=closest(lut,k*t.drift[model,:3])
                got=t.match_known(f,d,off)==5
                parts=[]
                for j,h in enumerate(raw):
                    keep=abs(h.f-f0)<1.e4
                    v=np.r_[h.f[keep],f[j]]
                    a=np.argsort(v)
                    parts.append(Hits(np.r_[h.row[keep],-11-j][a],v[a],
                                      np.r_[h.d[keep],d[j]][a],np.r_[h.sn[keep],25.][a],v[a]))
                _,rows=find_matches(t,parts,off,record=True)
                full=any(row['passed'] and row['row1']==-11 and row['row2']==-12 and
                         row['row3']==-13 for row in rows)
                assert full==got
                if got:
                    found+=1
                    forced=list(off)
                    h=forced[0]
                    forced[0]=Hits(h.row,h.f,h.d,h.sn,np.sort(np.r_[h.full,f[0]+300]))
                    assert t.match_known(f,d,forced)==3
        assert found>=5 and attempted==36
        check['full_insertions_checked']=attempted
        check['full_insertions_recovered_and_vetoed']=found
        report.append(check)
    stage=pd.read_csv(ROOT/'stages.csv')
    associations=pd.read_csv(ROOT/'associations.csv')
    primary=stage[stage.trial=='primary']
    assert (primary.clear_moving==0).all()
    assert len(associations[associations.trial=='primary'])==primary.joint_tracks.sum()==931
    assert (stage[stage.trial=='permuted'].joint_tracks==0).all()
    assert len(associations[associations.passed])==106
    (ROOT/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)


if __name__=='__main__':
    verify()
