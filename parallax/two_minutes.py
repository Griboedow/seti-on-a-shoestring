"""Test all short-cadence overlaps with a viable Gaia sequence in a single sample."""
from ccd import ROOT,SCR,save,np,pd,sys,time
from images import verify
sys.path.insert(0,str(ROOT.parent/'sync'))
import archive
archive.CACHE = SCR

def plan():
    x = pd.read_csv(ROOT/'short.csv')
    d = pd.read_csv(ROOT/'sequence.csv')
    p = pd.read_csv(ROOT/'overlap.csv')
    x = x.merge(d[d.reason=='predict'],on=['source_id','event'],validate='one_to_one')
    x = x.merge(p[['source_id','event','camera','ccd']],on=['source_id','event'],validate='one_to_one')
    x['forecast_pdc'] = x.fraction*20./120.
    x = x.rename(columns={'camera':'Camera','ccd':'CCD'})
    save(x,'fast_plan.csv')
    return x

def measure(r,meta):
    with np.load(archive.lcpath(r.TICID,r.sector),allow_pickle=False) as dat:
        t = dat['time']
        assert dat['sha256'].item()==meta['sha256']
        centre = r.bjd+.5*(r.lo_sec+r.hi_sec)/86400
        i = np.nanargmin(abs(t-centre))
        gap = (t[i]-r.bjd)*86400.
        out = dict(midpoint_sec=gap,quality=dat['flag'][i])
        if gap-58>r.lo_sec or gap+58<r.hi_sec:
            return dict(reason='split or gap',**out)
        valid = np.isfinite(t+dat['pdc']+dat['sap'])&(dat['flag']==0)
        if not valid[i] or not .7<=meta['crowd']<=1.:
            return dict(reason='mask',**out)
        dt = (t-t[i])*1440
        m = [valid&(dt>=-66)&(dt<=-12),valid&(dt>=12)&(dt<=66)]
        if min(a.sum() for a in m)<15:
            return dict(reason='baseline',**out)
        for k,factor in [('pdc',1.),('sap',meta['crowd'])]:
            y = dat[k]
            left,right = [np.median(y[a]) for a in m]
            res = np.r_[y[m[0]]-left,y[m[1]]-right]
            sigma = max(1.4826*np.median(abs(res)),dat['e'+k][i])*1.06
            low,high = (y[i]-max(left,right))/sigma,(y[i]-min(left,right))/sigma
            forecast = factor*r.forecast_pdc*.5*(left+right)/sigma
            out.update({k+'_low':low,k+'_high':high,k+'_expected':forecast,
                        k+'_missing':forecast>=5 and forecast-high>=5 and low+forecast>=5})
        return dict(reason='ok',missing=out['pdc_missing'] and out['sap_missing'],**out)

def run():
    verify()
    rows = []
    for r in pd.read_csv(ROOT/'fast_plan.csv').itertuples():
        for trial in range(3):
            meta = archive.download(r)
            if meta['status']=='ok':
                break
            time.sleep(20*(trial+1))
        assert meta['status']=='ok',meta['status']
        outcome = measure(r,meta)
        rows.append(dict(source_id=r.source_id,event=r.event,**meta,**outcome))
    if rows:
        a = pd.DataFrame(rows)
        print(a.reason.value_counts())
        save(a,'fast_check.csv')

if __name__ == '__main__':
    if '--plan' in sys.argv:
        print(len(plan()),'short predictions')
    else:
        run()
