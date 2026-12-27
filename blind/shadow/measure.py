"""Fixed-date crossing test and conditional recovery on the six HST visits."""
import itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from astropy.time import Time
from geometry import radius, profile, RING, FWHM

HERE = Path(__file__).resolve().parent
P = np.array(list(itertools.permutations(range(6))))
# Rows of P assign dates to images. Row zero preserves chronology.
SPLITS = ([0,2],[1,3])


def stack(rolls):
    return np.ma.median(np.ma.masked_invalid(rolls),axis=1).filled(np.nan)


class Study:
    def __init__(self):
        raw = np.load(HERE/'stamps.npz')
        meta = pd.read_csv(HERE/'alignment.csv').groupby('epoch').mean(numeric_only=True)
        self.e,self.n = raw['x'],raw['y']
        self.epochs = meta
        self.date = [t[:10] for t in Time(meta.mjd,format='mjd').isot]
        self.center = meta[['east','north']].to_numpy()
        self.r = np.array([radius(self.e+a,self.n+b) for a,b in self.center])
        self.rolls = raw['rolls'].astype(float)
        self.all = stack(self.rolls)
        self.pairs = [stack(self.rolls[:,i]) for i in SPLITS]
        self.controls = {k:raw[k].astype(float) for k in ('west','east')}
        self.ap = np.hypot(self.e,self.n)<=.9
        self.mask = self.ap & np.isfinite(self.pairs).all(axis=(0,1))
        assert np.isfinite(self.rolls[:,:,self.mask]).sum(axis=1).min()>=2
        ref = self.all[:2].mean(axis=0)
        assert np.isfinite(ref).all()
        self.light = np.maximum(0,gaussian_filter(ref,.8))
        # Positive local tangent points east and slightly south.
        ue,un = self.center[:2].mean(axis=0)
        self.test = (self.n*ue-self.e*un)>=0
        dn,de = np.gradient(self.light)
        self.x = np.stack([np.ones_like(self.e),self.e,self.n,self.light,de,dn],axis=-1)

    def evaluate(self, images, loss, test=True, mask=None, shuffle='dates'):
        keep = (self.mask if mask is None else mask)&(self.test==test)
        dates = [4,5] if test else [2,3]
        q,_ = np.linalg.qr(self.x[keep])
        def changes(cube,perms):
            raw = cube[:,keep]
            a = raw-(raw@q)@q.T
            return a[perms[:,dates]]-a[perms[:,:2]].mean(axis=1,keepdims=True)
        d = changes(-images,P if shuffle=='images' else P[:1])
        h = changes(loss,P if shuffle=='dates' else P[:1])
        prod = (d*h).sum(axis=(1,2))
        info = (h*h).sum(axis=(1,2))
        return prod/info,info,(d*d).sum(axis=(1,2))

    def test_loss(self, tag, center=RING,width=FWHM):
        loss = self.light*profile(self.r,center,width)
        train=self.evaluate(self.all,loss,False)[0][0]
        scores,info,err=self.evaluate(self.all,loss)
        qa,qb=[self.evaluate(pair,loss)[0][0] for pair in self.pairs]
        val=scores[0]
        cut=np.percentile(scores,99)
        gain=(2*val-train)*train*info[0]/err[0]
        delta=(loss[4:]-loss[:2].mean(axis=0))[:,self.mask&self.test]
        retained=info[0]/np.sum(delta**2)
        ratio=.10*np.sqrt(info[0]/err[0])
        res=dict(model=tag,center_au=center,width_au=width,train=train,validation=val,
                 split_14=qa,split_25=qb,sse_gain=gain,date_q99=cut,
                 squared_template_retained=retained,rms_10pct_over_residual=ratio,
                 ge=int(np.count_nonzero(scores>=val-1e-12)),
                 passes=bool(min(train,val,qa,qb,gain,val-cut)>0))
        return res,scores,loss

    def recover(self,loss,cut):
        # Linear in imposed losses, with the galaxy estimate, centroiding,
        # masks, projection and threshold frozen. Recycle actual backgrounds.
        tr = self.evaluate(self.all,loss,False,shuffle='images')[0]
        val = self.evaluate(self.all,loss,shuffle='images')[0]
        qa,qb=[self.evaluate(pair,loss,shuffle='images')[0] for pair in self.pairs]
        rows = []
        for f in [-.25,-.10,-.04,0.,.04,.10,.25]:
            train,v,a,b = tr+f,val+f,qa+f,qb+f
            improves = (2*v-train)*train>0
            passes=(train>0)&(a>0)&(b>0)&improves&(v>cut)&(v>0)
            rows.append(dict(peak=f,n=len(P),threshold_only=(v>cut).sum(),
                             all_pass=passes.sum(),recovery=passes.mean()))
        return pd.DataFrame(rows)

    def displaced(self,loss):
        for key,rolls in self.controls.items():
            support=self.ap&(np.isfinite(rolls).sum(axis=1)>=2).all(axis=0)
            # Copy the galaxy filter onto adjacent sky for an artifact check.
            for test in (False,True):
                n=(support&(self.test==test)).sum()
                row=dict(location=key,side='validation' if test else 'train',pixels=n)
                if n>60:
                    scores,_,_=self.evaluate(stack(rolls),loss,test,support)
                    row.update(slope=scores[0],date_q99=np.percentile(scores,99))
                yield row

    def timeline(self):
        for i in range(6):
            e,n=self.center[i]
            w=self.light[self.mask]
            h=profile(self.r[i,self.mask])
            yield dict(epoch=i+1,date=self.date[i],east=e,north=n,au=radius(e,n),
                       fraction_weighted=(h@w)/w.sum(),
                       usable_rolls_min=np.min(np.isfinite(self.rolls[i,:,self.mask]).sum(axis=1)))


def save(name,rows):
    data = pd.DataFrame(rows)
    print(data.to_string(index=False))
    data.to_csv(HERE/(name+'.csv'),index=False,float_format='%.10g')


def main():
    s=Study()
    print('Aperture, train and validation pixels',s.ap.sum(),(s.mask&~s.test).sum(),(s.mask&s.test).sum())
    save('track',s.timeline())
    primary,_,loss=s.test_loss('narrow')
    cases = [primary,s.test_loss('broad',width=58.7)[0],
             s.test_loss('inner',center=RING-8)[0],s.test_loss('outer',center=RING+8)[0]]
    save('results',cases)
    save('recovery',s.recover(loss,primary['date_q99']))
    save('controls',s.displaced(loss))


if __name__=='__main__':
    main()
