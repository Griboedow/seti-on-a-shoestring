"""Apply the pre-existing spectral template to the second comparison group exactly once."""
from pathlib import Path
import sys,json,time
from datetime import datetime,timezone
import pandas as pd,numpy as np
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
sys.path.insert(0,str(ROOT.parent/'colour'))
import spectrum as sp,quality,red_edge

def save(rows,name):
    pd.DataFrame(rows).to_csv(ROOT/name,index=False,lineterminator='\n',float_format='%.13g')

def edges(a,base):
    v=sp.within(a,6)
    blue=v.wave<=4.8
    b,r=int(blue.sum()),int((~blue).sum())
    d=dict(nmid=b,nred=r,eligible=b>=3 and r>=3 and b+r>=7)
    if not b*r:return d
    d.update(red_edge.stats(a,base))
    def diff(x):return x[~blue].median()-x[blue].median()
    def ratio(x):return x[~blue].median()/x[blue].median()-1.
    d.update(unflattened=ratio(v.mJy*v.wave**2),offset=v.offset.median(),d_offset=diff(v.offset),
        pixel_phase=v.pixel_phase.median(),d_pixel=diff(v.pixel_phase),
        median_sky=v.sky.median(),sky_difference=diff(v.sky),outer_peak=v.outer_peak.median(),
        peak_difference=diff(v.outer_peak),noise=v.scatter.median(),median_snr=v.snr.median(),
        median_mid_um=v.wave[blue].median(),median_red_um=v.wave[~blue].median(),
        separation_um=diff(v.wave),day_gap=diff(v.mjd),n_rejected_pixels=int((v.n_total-v.n_good).sum()))
    return d

def diagnostic(v,base):
    v=v.copy()
    v['offset']=np.hypot(v.dx,v.dy)
    v['pixel_phase']=np.hypot(v.x+v.dx-np.rint(v.x+v.dx),v.y+v.dy-np.rint(v.y+v.dy))
    v['relative']=v.mJy/base(v.wave)
    return v

def original():
    data=sp.data()
    refs=sp.pool(data,6)
    assert refs.id.nunique()==20
    base=sp.spectrum(refs,6,.045)
    a=data[(data.id==sp.ID)&data.accepted&(data.det==6)].copy()
    old=pd.read_csv(sp.ROOT/'quality.csv',dtype={'id':str})
    a['outer_peak']=a.key.map(old.set_index('key').outer_peak)
    a=diagnostic(a,base).sort_values('mjd')
    rows={t:edges(g,base) for t,g in a.groupby('release')}
    check=pd.read_csv(sp.ROOT/'edge.csv',dtype={'id':str})
    for key,value in rows.items():
        prev=check[(check.id==sp.ID)&(check.width==.045)&(check.epoch==key)].iloc[0]
        np.testing.assert_allclose(value['contrast'],prev.contrast,rtol=0.,atol=1.e-10)
    return base,rows,a

def run():
    base,thresholds,target=original()
    targets=pd.read_csv(ROOT/'targets.csv',dtype={'id':str}).set_index('id')
    plan=pd.read_csv(ROOT/'selection.csv',dtype={'id':str})
    q=pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
    assert q.key.is_unique and q.key.isin(plan.key).all() and (q.det==6).all()
    assert len(targets)==85 and set(plan.id)==set(targets.index)
    assert not set(q.id).intersection(sp.data().id)
    quality.SCR=SCR
    v=diagnostic(q[q.accepted].copy(),base)
    v['outer_peak']=[quality.neighbor(r) for r in v.itertuples()]
    save(v[['id','key','mjd','wave','bandwidth','relative','sky','offset','pixel_phase','outer_peak']],'samples.csv')
    rows=[]
    epochs=[]
    for name in targets.index:
        a=v[v.id==name].sort_values('mjd')
        d=edges(a,base)
        rows.append(dict(id=name,scheduled=int((plan.id==name).sum()),available=int((q.id==name).sum()),
            accepted=len(a),**d))
        for j,g in a.groupby((a.mjd.diff()>=30.).cumsum()):
            epochs.append(dict(id=name,season=j+1,first=g.mjd.min(),last=g.mjd.max(),**edges(g,base)))
    t=pd.DataFrame(rows).merge(targets.reset_index()[['id','beta','bp_rp','jk','mk','d2','Ksmag']],validate='one_to_one')
    t['abs_beta']=abs(t.beta)
    for name,value in thresholds.items():
        t['reaches_'+name]=t.eligible&(t.contrast>=value['contrast'])
        t['raw_reaches_'+name]=t.eligible&(t.unflattened>=value['unflattened'])
    save(t,'comparison.csv')
    save(epochs,'seasons.csv')
    save([dict(epoch=k,**v) for k,v in thresholds.items()],'thresholds.csv')
    good=t[t.eligible]
    checks=[]
    for key in ['beta','abs_beta','bp_rp','jk','mk','d2','Ksmag','nmid','nred','median_mid_um','median_red_um',
                'separation_um','day_gap','offset','d_offset','pixel_phase','d_pixel','median_sky','sky_difference',
                'outer_peak','peak_difference','noise','median_snr']:
        a=good[['contrast',key]].dropna()
        checks.append(dict(variable=key,n=len(a),spearman=spearmanr(a.contrast,a[key]).statistic))
    save(checks,'correlations.csv')
    print('Images',len(q),len(v),'stars',len(good),'of',len(t))
    print(good[['reaches_dr1','reaches_qr3','raw_reaches_dr1','raw_reaches_qr3']].sum())
    print(good.contrast.describe())
    print(good.nlargest(6,'contrast')[['id','nmid','nred','contrast','unflattened','outer_peak']])

if __name__=='__main__':
    if '--original' in sys.argv:
        print({name:d['contrast'] for name,d in original()[1].items()})
    else:
        while not (ROOT/'photometry.csv').exists():
            if '--watch' not in sys.argv:raise RuntimeError('Run observe.py first')
            if datetime.now(timezone.utc)>=datetime(2026,12,16,0,10,tzinfo=timezone.utc):sys.exit(1)
            time.sleep(300)
        run()
