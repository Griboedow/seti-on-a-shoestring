"""Line-centre checks, CO-window interpolation, and a cool foreground scale.

Line data are from Li et al. (2015) through ExoMol. See findings.md for credits.
"""
import numpy as np
import pandas as pd
from sampling import ROOT,SCR,d6_data,d3_metadata,raw,fid,convolve,d3_ratio,d6_ratio,RELEASES

C = 299792.458
C2 = 1.438776877


def lines():
    s = pd.read_csv(SCR/'co.states',sep=r'\s+',names=['idx','E','g','J','v','p']).set_index('idx')
    t = pd.read_csv(SCR/'co.trans',sep=r'\s+',names=['up','lo','A','nu'])
    lo,hi = s.loc[t.lo].reset_index(),s.loc[t.up].reset_index()
    t['dv'] = hi.v-lo.v
    t['vlow'] = lo.v
    t['wave'] = 1.e4/t.nu
    assert np.max(abs(t.nu-(hi.E-lo.E)))<.002
    for temp in [4,10,30,3000]:
        partition = np.sum(s.g*np.exp(-C2*s.E/temp))
        # Integrated absorption coefficient in cm per molecule in LTE.
        t[str(temp)] = (hi.g*t.A*np.exp(-C2*lo.E/temp)*(-np.expm1(-C2*t.nu/temp))/
                        (8*np.pi*C*1.e5*t.nu**2*partition))
    return t.sort_values('wave')


def strongest(t,order):
    a,b = (4.3,5.15) if order==1 else (2.055,2.50)
    z = t[(t.dv==order)&t.wave.between(a,b)]
    return z[z['3000']>.003*z['3000'].max()].copy()


def align(s,z):
    x,w = z.wave.to_numpy(),z['3000'].to_numpy()
    def at(v):
        y = np.interp(x*(1+v/C),s['wave'],s['fnu'])
        return w@y
    velocities = np.arange(-120,121)
    depth = [1.-2*at(v)/(at(v-30)+at(v+30)) for v in velocities]
    return pd.DataFrame(dict(shift_kms=velocities,depth=depth,n_lines=len(x)))


def erase(s,positions,radius,shift):
    wave,flux = s['wave'],s['fnu']
    left = np.searchsorted(wave,positions*(1+(shift-radius)/C))
    right = np.searchsorted(wave,positions*(1+(shift+radius)/C))
    tag = np.zeros(len(wave)+1,int)
    np.add.at(tag,left,1)
    np.add.at(tag,right,-1)
    mask = tag.cumsum()[:-1]>0
    result = flux.copy()
    result[mask] = np.interp(wave[mask],wave[~mask],flux[~mask])
    return dict(wave=wave,fnu=result),mask


def compare(t,s):
    a,_ = d6_data()
    b = d3_metadata()
    y = convolve(s,a)[0]
    x = convolve(s,b)[0]
    k = strongest(t,2)
    m = strongest(t,1)
    mask = np.r_[k.wave,m.wave]
    lines6,lines3 = align(s,m),align(s,k)
    lines6['order'] = 1
    lines3['order'] = 2
    pd.concat([lines6,lines3]).to_csv(ROOT/'alignment.csv',index=False,float_format='%.9g')
    rows = []
    for radius in [6,12,18]:
        # Shift the entire set of line centres together to retain their spacing.
        for shift in [0,*np.arange(-300,-59,20),*np.arange(60,301,20)]:
            repl,flag = erase(s,mask,radius,shift)
            yy = convolve(repl,a)[0]
            xx = convolve(repl,b)[0]
            for f in ([.25,.5,1.] if shift==0 else [1.]):
                yy1,xx1 = 1+f*(yy/y-1),x+f*(xx-x)
                w = s['wave']
                row = dict(radius_kms=radius,shift_kms=shift,weight=f,
                           mask6=flag[(w>=4.45)&(w<=4.98)].mean(),mask3=flag[(w>=2.18)&(w<=2.405)].mean())
                for rel in RELEASES:
                    row['d6_'+rel] = d6_ratio(a,yy1,rel)[0]
                    row['change_d3_'+rel] = d3_ratio(b,xx1,rel)[0]-d3_ratio(b,x,rel)[0]
                    row['d6_added_'+rel] = np.median(yy1[a.release==rel])-1
                rows.append(row)
    rows = pd.DataFrame(rows)
    rows.to_csv(ROOT/'interpolation.csv',index=False,float_format='%.9g')
    print(rows[rows.shift_kms==0].round(5).to_string(index=False))
    print(rows[rows.shift_kms!=0].groupby('radius_kms')[['d6_dr1','d6_qr3']].agg(['min','max']).round(5))


def foreground(t,s):
    # Delta-function lines on a stellar background, optically thin response.
    # For an area in wavenumber and photon weighting, dln(lambda) = -dnu/nu.
    # Saturation can only decrease each channel loss under this approximation.
    a,_ = d6_data()
    v = t[(t.dv==1)&t.wave.between(4.3,5.15)]
    continuum = convolve(s,a)[0]
    sigma = a.bandwidth.to_numpy()[:,None]/np.sqrt(8*np.log(2.))
    cen = a.wave.to_numpy()[:,None]
    response = np.exp(-.5*((v.wave.to_numpy()[None,:]-cen)/sigma)**2)/(np.sqrt(2*np.pi)*sigma/cen)
    rows = []
    for temp in [4,10,30]:
        for scale in [1.4e16,1.e18]:
            for rv in [-150,-75,-15,0,15,75,150]:
                star = np.interp(v.wave/(1+rv/C),s['wave'],s['fnu'])
                base = continuum if not rv else convolve(s,a,velocity=rv)[0]
                loss = scale*(response@(v[str(temp)]*star/v.nu).to_numpy())/base
                row = dict(temp_K=temp,column_cm2=scale,star_rv=rv,max_loss=loss.max(),median_loss=np.median(loss))
                for rel in RELEASES:
                    row['d6_'+rel] = d6_ratio(a,1.-loss,rel)[0]
                rows.append(row)
    out = pd.DataFrame(rows)
    print(out.groupby('column_cm2')[['d6_dr1','d6_qr3','max_loss']].max())
    out.to_csv(ROOT/'foreground.csv',index=False,float_format='%.9g')


if __name__=='__main__':
    data = lines()
    model = raw(fid('ACES'))
    compare(data,model)
    foreground(data,model)
