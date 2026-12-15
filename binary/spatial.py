"""Summarize the displaced-source measurements and the preselected spectral model."""
from fit import ROOT,SCR,plan
import numpy as np,pandas as pd,sys,json
from astropy.io import fits
IR=ROOT.parent/'infrared'/'data'
def bb(w,temp):
    return w**-5/np.expm1(14387.76877/w/temp)
def prediction(w,temp):
    # W3 reference flux, synthesized with the same Vega file and photon
    # response as the stellar screen. No scaling to the SPHEREx data.
    v=fits.getdata(IR/'vega.fits',1)
    lam,q=np.loadtxt(IR/'RSR-W3.txt',usecols=(0,1)).T
    vega=np.interp(lam*1.e4,v['WAVELENGTH'],v['FLUX'])
    norm=np.trapezoid(vega*q*lam,lam)*(10**(-.4*7.437)-10**(-.4*7.711))
    f=bb(w,temp)*norm/np.trapezoid(bb(lam,temp)*q*lam,lam)
    return f*(w*1.e4)**2/2.99792458e18*1.e26  # mJy
def augment(d):
    d=d.copy()
    d['season']=np.searchsorted([61020.,61200.],d.mjd)
    for t in (400,582):
        d[f'model{t}']=prediction(d.wave.to_numpy(),t)
    d['ring_center']=d[[f'ring{i:02d}' for i in range(1,16)]].median(axis=1)
    d['differential']=d.fixed_frac-d.ring_center
    d['diff_mJy']=d.differential*d.star_mJy
    d['ratio582']=d.diff_mJy/d.model582
    d['ratio400']=d.diff_mJy/d.model400
    return d
def summarize(d,label):
    groups=[]
    for det,obs in d.groupby('det'):
        for season in [-1,0,1,2]:
            g=obs if season==-1 else obs[obs.season==season]
            if not len(g):continue
            q=g[g.accepted]
            if not len(q):continue
            med=q.median(numeric_only=True)
            rot=med[[f'ring{i:02d}' for i in range(16)]].values.astype(float)
            neighborhood=med[[f'grid_{i}_{j}' for i in range(5) for j in range(5)]].values.astype(float)
            groups.append(dict(reduction=label,detector=det,season=season,n=len(q),attempted=len(g),
               times=int((q.sort_values('mjd').mjd.diff()>.04).sum()+1),flux=med.star_mJy,old=med.fixed_mJy,
               fixed_pct=med.fixed_frac*100,control_pct=np.median(rot[1:])*100,
               diff_pct=med.differential*100,old_minus_ring=med.diff_mJy,ring_rank=1+int(np.sum(rot[1:]>=rot[0])),
               ring_lo=np.min(rot[1:])*100,ring_hi=np.max(rot[1:])*100,
               grid_max_pct=np.max(neighborhood)*100,model582=med.model582,model400=med.model400,
               ratio582=med.ratio582,ratio400=med.ratio400,recovered=med.injection_recovery,
               scatter_pct=100*1.4826*np.median(abs(q.differential-med.differential))))
    return groups
def go(partial=False):
    rec=[]
    for name in ['fits','neighbor']:
        if partial:
            d=pd.DataFrame([json.loads(p.read_text()) for p in sorted((SCR/name).glob('obs*.json'))])
        else:d=pd.read_csv(ROOT/(name+'.csv'))
        d=augment(d)
        rec.extend(summarize(d,name))
        if not partial:
            d[d.accepted][['key','det','season','mjd','wave','star_mJy','fixed_mJy','fixed_frac','ring_center','diff_mJy',
                         'model582','model400','ratio582','ratio400','injection_recovery']].to_csv(ROOT/(name+'_position.csv'),index=False)
    table=pd.DataFrame(rec)
    print(table[(table.detector==6)&(table.season==-1)].round(4).to_string(index=False))
    if not partial:table.to_csv(ROOT/'spatial.csv',index=False)
if __name__=='__main__':go('--partial' in sys.argv)
