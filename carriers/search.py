"""Run the frozen orbital carrier search, vetoes and cadence permutations."""
from itertools import permutations, product, combinations
import json
import numpy as np
import pandas as pd

from catalogue import ROOT
from ephemeris import ORBITS, SCANS, REFERENCE, orbit, tracks
from archive import Archive, nearest, mode

SELECTION=pd.read_csv(ROOT/'selection.csv')
ACTIVE=SELECTION[SELECTION.accepted]
TOL_HZ=15.
MIN_MODELS=3


def index_list(s):
    return tuple(map(int,s.split()))


def orbit_index(row):
    return int(ORBITS.index[ORBITS.pl_name==row.planet][0])


def bins_mask(hz,accepted):
    return np.isin((np.floor(hz/1e7)*10+5).astype(int),accepted)


def slope_ok(expected,observed):
    return np.abs(expected-observed)<=.025+.065*np.abs(expected)


class Templates:
    def __init__(self,row,mock=False,flip=False,midpoint=False):
        self.target=orbit_index(row)
        on,off=index_list(row.on),index_list(row.off)
        if mock:on,off=off,on
        self.on,self.off=on,off
        self.bins=index_list(row.bins_MHz)
        logdop,earth=orbit(self.target,on+off,flip=flip)
        shift,drift,curve=tracks(logdop)
        rest=tracks(earth)[1][:3]
        if midpoint:
            shift=REFERENCE*np.expm1(logdop[:,:,1]-logdop[:,0,1,None])
            drift=drift/np.exp(logdop[:,0,1,None]-logdop[:,0,0,None])
        self.shift=shift
        self.drift=drift
        self.curve=curve
        self.rest=rest
        d=drift[:,:3]
        self.sense=np.sign(np.median(d[:,0]-rest[0]))
        diff=(d-rest[None,:])*self.sense
        low,high=np.quantile(d[:,0],[.025,.975])
        self.lo=np.maximum(.04/np.maximum(np.min(abs(d),axis=1),1e-12),
                           .12/np.maximum(np.min(diff,axis=1),1e-12))
        self.hi=np.minimum(1.98/np.max(abs(d),axis=1),3./np.max(abs(curve[:,:3]),axis=1))
        self.hi[(d[:,0]<low)|(d[:,0]>high)]=0.

    def start(self,f,d,i=0):
        # The unknown carrier scale is set by the earliest available hit.
        scale=f/(REFERENCE+self.shift[:,i])
        ok=(self.lo<=scale)&(scale<=self.hi)&slope_ok(self.drift[:,i]*scale,d)
        if i:
            ok &= bins_mask(scale*REFERENCE,self.bins)
        return np.flatnonzero(ok),scale

    def off_filter(self,draws,scale,off):
        pred=scale[draws,None]*(REFERENCE+self.shift[draws,3:])
        dist=np.stack([nearest(o.full,pred[:,i]) for i,o in enumerate(off)],axis=1)
        return draws[np.all(dist>30.,axis=1)]

    def match_known(self,f,d,off):
        # The matching rule for an identified synthetic injection. Other ON
        # hits cannot affect it because the protocol has no isolation cut.
        if not bins_mask(f[:1],self.bins)[0]:return 0
        ix,k=self.start(f[0],d[0])
        if len(ix)<MIN_MODELS:return 1
        for slot in [1,2]:
            ok=(abs(f[slot]-f[0]-self.shift[ix,slot]*k[ix])<=TOL_HZ)
            ok&=slope_ok(self.drift[ix,slot]*k[ix],d[slot])
            ix=ix[ok]
        if len(ix)<MIN_MODELS:return 2
        if any(np.any(nearest(o.full,f)<=600) for o in off):return 3
        if len(self.off_filter(ix,k,off))<MIN_MODELS:return 4
        return 5


def find_matches(t,hits,off,slots=(0,1,2),sign=1,record=False):
    """Count unique anchor rows and retain all surviving associations."""
    first=slots[0]
    a=hits[first]
    active=np.flatnonzero(bins_mask(a.f,t.bins)) if not first else np.arange(len(a.f))
    fixed=np.sort(np.concatenate([o.full for o in off]))
    clean=[nearest(fixed,h.f) for h in hits]
    stats=dict(anchor_hits=len(active),support_hits=0,all_frequencies=0,
               joint_tracks=0,clear_fixed=0,clear_moving=0)
    detail=[]
    for i in active:
        f=a.f[i]
        idx,k=t.start(f,sign*a.d[i],first)
        if len(idx)<MIN_MODELS:continue
        stats['support_hits']+=1
        matches=[]
        allfreq=True
        for slot in slots[1:]:
            b=hits[slot]
            expected=(t.shift[idx,slot]-t.shift[idx,first])*k[idx]
            lo=np.searchsorted(b.f,f+expected.min()-TOL_HZ)
            hi=np.searchsorted(b.f,f+expected.max()+TOL_HZ,side='right')
            options=[]
            freq_match=False
            for j in range(lo,hi):
                keep=abs((b.f[j]-f)-expected)<=TOL_HZ
                if keep.sum()<MIN_MODELS:continue
                freq_match=True
                valid=idx[keep]
                ok=slope_ok(k[valid]*t.drift[valid,slot],sign*b.d[j])
                if ok.sum()>=MIN_MODELS:
                    options.append((j,valid[ok]))
            matches.append(options)
            allfreq &= freq_match
        if allfreq:stats['all_frequencies']+=1
        reached=set()
        for choice in product(*matches):
            js=[i]+[z[0] for z in choice]
            common=choice[0][1]
            for other in choice[1:]:
                common=np.intersect1d(common,other[1],assume_unique=True)
            if len(common)<MIN_MODELS:continue
            reached.add('joint_tracks')
            gap=min(clean[slot][j] for slot,j in zip(slots,js))
            viable=np.array([],dtype=int)
            if gap>600:
                reached.add('clear_fixed')
                viable=t.off_filter(common,k,off)
                if len(viable)>=MIN_MODELS:reached.add('clear_moving')
            if not record:continue
            rows=dict(slots=''.join(str(x+1) for x in slots),draws=len(common),gap_Hz=gap,
                      after_off=len(viable),passed=len(viable)>=MIN_MODELS)
            for slot,j in zip(slots,js):
                for key,val in hits[slot].parts(j).items():rows[key+str(slot+1)]=val
            take=viable if len(viable)>=MIN_MODELS else common
            for slot in range(3):
                fs=k[take]*(REFERENCE+t.shift[take,slot])
                rows[f'pred_hz{slot+1}']=float(np.median(fs))
                rows[f'pred_d{slot+1}']=float(np.median(k[take]*t.drift[take,slot]))
                if slot not in slots:
                    rows['absent_nearest_Hz']=float(nearest(hits[slot].full,np.median(fs)))
                    rows['absent_min_pred_Hz']=float(fs.min())
                    rows['absent_max_pred_Hz']=float(fs.max())
            if rows['passed'] and len(slots)==3:
                rows['models']=' '.join(map(str,viable))
            detail.append(rows)
        for key in reached:stats[key]+=1
    return stats,detail


def run():
    archive=Archive()
    cache={}
    records=[]
    stages=[]
    scan_info=[]
    distribution=np.array([1],dtype=np.int64)
    for i,row in ACTIVE.iterrows():
        a,b=index_list(row.on),index_list(row.off)
        for scan in a+b:
            h=cache[scan]=archive.scan(scan)
            counts=np.bincount(mode(h.d),minlength=2)
            scan_info.append(dict(scan=scan,role='on' if scan in a else 'off',
                                  star=SCANS.name.iloc[scan],total=len(h.full),band_nonzero=len(h.f),
                                  mode0=counts[0],mode1=counts[1]))
        common=dict(visit=int(i),planet=row.planet,run=row.run)
        def trial(t,name,seq=(0,1,2),slots=(0,1,2),sign=1,keep=False):
            hits=[cache[t.on[j]] for j in seq]
            off=[cache[s] for s in t.off]
            result,details=find_matches(t,hits,off,slots,sign,keep)
            prefix=dict(common,trial=name,order=''.join(str(j+1) for j in seq))
            stages.append({**prefix,**result})
            records.extend(({**prefix,**r} for r in details))
            return result
        t=Templates(row)
        actual=trial(t,'primary',keep=True)
        counts=[actual['clear_moving']]
        for order in list(permutations(range(3)))[1:]:
            counts.append(trial(t,'permuted',seq=order)['clear_moving'])
        distribution=np.convolve(distribution,np.bincount(counts))
        trial(Templates(row,mock=True),'off_as_target',keep=True)
        trial(t,'reverse_drift',sign=-1,keep=True)
        trial(Templates(row,midpoint=True),'midpoint',keep=True)
        if ORBITS.pl_orbeccen.iloc[t.target]>0:
            trial(Templates(row,flip=True),'opposite_omega',keep=True)
        for slots in combinations(range(3),2):
            trial(t,'pair_'+''.join(str(j+1) for j in slots),slots=slots,keep=True)
        print(i,row.planet,actual,'permutations',counts,'details so far',len(records),flush=True)
    table=pd.DataFrame(stages)
    table.to_csv(ROOT/'stages.csv',index=False)
    pd.DataFrame(scan_info).to_csv(ROOT/'scan_modes.csv',index=False)
    pd.DataFrame(records).to_csv(ROOT/'associations.csv',index=False,float_format='%.12g')
    actual=int(table.loc[table.trial=='primary','clear_moving'].sum())
    assert int(distribution.sum())==6**len(ACTIVE)
    outcome=dict(primary=actual,permutations=int(distribution.sum()),
                 greater_equal=int(distribution[actual:].sum()),
                 tail=float(distribution[actual:].sum()/distribution.sum()),
                 counts={str(i):int(v) for i,v in enumerate(distribution) if v})
    (ROOT/'permutations.json').write_text(json.dumps(outcome,indent=2)+'\n')
    print(table.groupby('trial')[['support_hits','joint_tracks','clear_fixed','clear_moving']].sum())
    print('Permutation tail',outcome['tail'])


if __name__=='__main__':
    run()
