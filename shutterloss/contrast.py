"""Look for brief TESS deficits that disappear from the slower integration."""
import hashlib
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from astropy.io import fits

from acquire import ROOT,SCRATCH

AUX = ['SAP_BKG','MOM_CENTR1','MOM_CENTR2']
FIELDS = ['tic','sector','camera','ccd','x','y','crowd','group','sign','cadence','time',
          'depth','pdc','loss','score','aux','comparisons','coincident','survives']
TRIALS = ['tic','sector','group','crowd','trial','level','through','depth','ok','coincident']


def data(entry,mode):
    f = SCRATCH/Path(getattr(entry,mode)).name
    if hashlib.sha256(f.read_bytes()).hexdigest()!=getattr(entry,mode+'_hash'):
        raise OSError(f'Archive file changed {f}')
    with fits.open(f) as h:
        assert int(h[0].header['TICID'])==entry.tic and h[0].header['SECTOR']==entry.sector
        assert h[1].header['NUM_FRM']==(10 if mode=='fast' else 60)
        a = h[1].data
        y,x = np.where((h[2].data & 2)!=0)
        x,y = x+h[2].header['CRVAL1P'],y+h[2].header['CRVAL2P']
        p = dict(camera=h[0].header['CAMERA'],ccd=h[0].header['CCD'],
                 mask=set(zip(x,y)),x=x.mean(),y=y.mean(),crowd=h[1].header.get('CROWDSAP',np.nan))
        fields = ['SAP_FLUX']+(['PDCSAP_FLUX']+AUX if mode=='fast' else [])
        d = np.column_stack([a[k].astype(float) for k in fields])
        t,c = a['TIME'].astype(float),a['CADENCENO'].astype(int)
        good = np.isfinite(t) & np.isfinite(a['TIMECORR']) & (a['QUALITY']==0)
        good &= np.all(np.isfinite(d),axis=1)
        p.update(t=t,c=c,raw_time=t-a['TIMECORR'],good=good,d=d)
    assert np.all(np.diff(c)>0)
    return p


def groups(f,s):
    wanted = s['c'][:,None]*6+np.arange(6)
    js = np.searchsorted(f['c'],wanted).clip(max=len(f['c'])-1)
    dt = (f['raw_time'][js]-s['raw_time'][:,None])*86400
    delta = abs(dt-(-50+20*np.arange(6)))
    present = s['good'] & np.all((f['c'][js]==wanted)&f['good'][js],axis=1)
    ok = present & np.all(delta<=.1,axis=1)
    idx = np.flatnonzero(ok)
    # Require all nine two-minute samples and their full set of fast samples.
    if len(idx)<9:
        return np.array([],int),js,present.sum(),ok.sum()
    keep = (idx[8:]-idx[:-8]==8) & (s['c'][idx[8:]]-s['c'][idx[:-8]]==8)
    return idx[4:-4][keep],js,present.sum(),ok.sum()


def baseline(a,idx,width):
    return sum(np.median(a[idx[:,None]+sign*np.arange(1,width+1)],axis=1)
               for sign in (-1,1))/2


def mad(x):
    return 1.4826*np.median(abs(x-np.median(x,axis=0)),axis=0)


def load(entry):
    f,s = data(entry,'fast'),data(entry,'slow')
    row = dict(tic=entry.tic,sector=entry.sector,group=entry.group)
    row.update({k:f[k] for k in ['camera','ccd','x','y','crowd']})
    if any(f[k]!=s[k] for k in ['camera','ccd','mask']) or len(f['mask'])==0:
        return dict(row,status='aperture'),None
    g,js,present,ok = groups(f,s)
    row.update(complete=present,aligned=ok,groups=len(g))
    if len(g)<500:
        return dict(row,status='sampling'),None
    for series,n in [(s,1),(f,2)]:
        med = np.median(series['d'][series['good'],:n],axis=0)
        if not (med>0).all():
            return dict(row,status='normalization'),None
        series['d'][:,:n] /= med
    ii = js[g].ravel()
    b = baseline(f['d'],ii,6)
    difference = b-f['d'][ii]
    loss = 6*s['d'][:,0]-f['d'][js,0].sum(axis=1)
    relative = loss[g]-baseline(loss,g,4)
    d,p = difference[:,:2].T
    aux = difference[:,2:]
    scales = mad(aux)
    aux_score = np.divide(abs(aux),scales,out=np.full_like(aux,np.inf),where=scales>0)
    aux_score[aux==0] = 0.
    sd,sp,sl = mad(d),mad(p),mad(relative)
    row.update(n=len(ii),sd=sd,sp=sp,sl=sl)
    if not min(sd,sp,sl)>0:
        return dict(row,status='scatter'),None
    neighbor = b[:,0,None]-f['d'][ii[:,None]+[-1,1],0]
    return dict(row,status='ok'),dict(c=f['c'][ii],t=f['t'][ii],d=d,p=p,l=np.repeat(relative,6),
                                     aux=aux_score.max(axis=1),neighbor=neighbor)


def detect(r,a,idx,sign=1,added=0.,through=0.):
    d = sign*a['d'][idx]+added
    p = sign*a['p'][idx]+added
    loss = sign*a['l'][idx]+added*(1-through)
    optical = (d>=.005)&(d<=.15)&(d>=8*r['sd'])&(p>=6*r['sp'])&(p>=.5*d)&(p<=2*d)
    optical &= (sign*a['neighbor'][idx]).max(axis=1)<=.35*d
    lost = optical & (loss>=6*r['sl']) & (loss>=.65*d) & (loss<=1.35*d)
    return dict(depth=d,pdc=p,loss=loss,optical=optical,lost=lost,
                score=np.minimum(d/r['sd'],loss/r['sl']),ok=lost & (a['aux'][idx]<=5))


def coincidence(a,idx,controls):
    # A usable sample in any of the three slots gives comparison coverage.
    c = a['c'][idx,None]+np.array([-1,0,1])
    counts = np.zeros(len(idx),int)
    veto = np.zeros(len(idx),bool)
    for other,peaks in controls:
        counts += np.any(np.isin(c,other),axis=1)
        veto |= np.any(np.isin(c,peaks),axis=1)
    return counts,veto


def analyze(entry,r,a,control):
    events,sim = [],[]
    for sign,label in [(1,'dip'),(-1,'peak')]:
        ids = np.arange(len(a['c']))
        out = detect(r,a,ids,sign)
        use = np.flatnonzero(out['lost'])
        counts,veto = coincidence(a,use,control[sign])
        r[label+'_6'] = (sign*a['d']>=6*r['sd']).sum()
        r[label+'_optical'] = out['optical'].sum()
        r[label+'_loss'] = len(use)
        r[label+'_clean'] = out['ok'].sum()
        r[label+'_event'] = np.sum(out['ok'][use]&~veto)
        for k,i in enumerate(use):
            e = dict(sign=sign,cadence=a['c'][i],time=a['t'][i],aux=a['aux'][i],
                     comparisons=counts[k],coincident=int(veto[k]),survives=int(out['ok'][i]&~veto[k]))
            e.update({k:r[k] for k in FIELDS[:8]})
            e.update({key:out[key][i] for key in ['depth','pdc','loss','score']})
            events.append(e)
    rng = np.random.default_rng([entry.tic,entry.sector,260926])
    idx = rng.choice(len(a['c']),min(256,len(a['c'])),replace=False)
    _,veto = coincidence(a,idx,control[1])
    for level in (.005,.02,.05,.10):
        for through in (0.,.5,1.):
            out = detect(r,a,idx,added=level,through=through)
            for i in range(len(idx)):
                sim.append((entry.tic,entry.sector,entry.group,r['crowd'],i,level,through,
                            out['depth'][i],int(out['ok'][i]&~veto[i]),int(veto[i])))
    return events,sim


def run(stage):
    manifest = pd.read_csv(ROOT/f'{stage}_files.csv')
    targets = pd.read_csv(ROOT/'targets.csv')
    chosen = manifest[manifest.status=='ok'].merge(targets[['tic','group']],on='tic')
    rows,events,trials = [],[],[]
    for sector,group in chosen.groupby('sector'):
        sources = []
        for entry in group.itertuples():
            row,a = load(entry)
            rows.append(row)
            if a is not None:
                sources.append((entry,row,a))
        for entry,r,a in sources:
            controls = {sign:[(b['c'],b['c'][sign*b['d']>=6*s['sd']]) for e,s,b in sources
                               if e.tic!=entry.tic] for sign in [1,-1]}
            found,sim = analyze(entry,r,a,controls)
            events.extend(found)
            trials.extend(sim)
        print(sector,len(sources),'usable',len(events),'cumulative triggers',flush=True)
    stats = pd.DataFrame(rows)
    stats.to_csv(ROOT/f'{stage}_coverage.csv',index=False,float_format='%.10g')
    pd.DataFrame(events,columns=FIELDS).to_csv(ROOT/f'{stage}_events.csv',index=False,float_format='%.12g')
    pd.DataFrame(trials,columns=TRIALS).to_csv(ROOT/f'{stage}_trials.csv.gz',index=False,
        float_format='%.9g',compression=dict(method='gzip',mtime=0))
    print(stats.status.value_counts())


if __name__ == '__main__':
    run('late' if '--late' in sys.argv else 'early')
