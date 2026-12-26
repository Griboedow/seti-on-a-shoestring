"""Offline cross-checks of the archived energy, radio, and optical results."""
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import c, GM_sun, sigma_sb
from astropy.modeling.models import BlackBody

ROOT = Path(__file__).resolve().parent


def read(folder,name):
    return pd.read_csv(ROOT/folder/(name+".csv"))


def spiders():
    a = read("spiders","inputs")
    b = read("spiders","limits")
    assert a.name.equals(b.name)
    days = a.pb_d.values * u.day
    ratio = b.q.values
    axis = (GM_sun*1.4*(1+ratio)*(days/(2*np.pi))**2)**(1/3)
    delay = (axis/c*np.sin(np.deg2rad(a.i_deg.values))).to_value(u.s)
    np.testing.assert_allclose(delay,b.light_s.values,rtol=1e-5)
    np.testing.assert_allclose(delay*ratio/(1+ratio),a.a1_lts,rtol=1e-5)
    np.testing.assert_allclose(b.gain*b.intercept,b.excess_over_power,rtol=1e-5)
    assert (b.gain>1).sum()==6 and b.favorable.max()<1 and b.T_bound.max()<.0132
    both=read("spiders","silhouette").merge(read("spiders","optical"),on="name")
    for row in both.itertuples():
        x,q=row.l1,row.mc/1.5
        assert abs(1/(1-x)**2-q/x**2+(1+q)*x-1)<1e-6
        assert 0<row.intercept<min(row.sphere,row.full_lobe)
        assert abs(row.optical_gain/(1-row.heat33/row.E33)-row.after_heat)<.0001


def cold():
    sky=read("cold","forecast")
    l=read("cold","lhs")
    for row in l.itertuples():
        def delta(freq):
            return BlackBody(row.K*u.K)(freq*u.GHz)-BlackBody(2.7255*u.K)(freq*u.GHz)
        omega=(.5*u.mJy/delta(row.GHz)).to(u.sr)
        for freq in (353,545):
            val=(delta(freq)*omega).to_value(u.Jy)
            np.testing.assert_allclose(val,getattr(row,f"S{freq}"),rtol=1e-6)
        area=(omega.to_value(u.sr)*4*(16.28*u.pc)**2).to(u.m**2)
        power=area*sigma_sb*(row.K**4-2.7255**4)*u.K**4
        np.testing.assert_allclose(power.to_value(u.W),row.W,rtol=1e-6)
    assert len(sky)==51
    witnesses=read("cold","witness")
    for r in witnesses.itertuples():
        ref=read("cold","geometry")
        data=ref[(ref["map"]=="ql3")&(ref.kind=="sampled")&(ref.GHz==r.GHz)].iloc[0]
        assert abs(r.fit_mJy-.5)<1e-4 and r.fraction>data.fraction
    images=read("cold","wings")
    assert (images.upper.iloc[-2:]>.75).all() and (images["sparse"]==0).all()


def planck():
    for name,pairs,fraction in (("map_fits",(20,11),.75),("secondary",(20,12),.75),("half",(15,4),.50)):
        d=read("cold",name).query("control==0")
        if "mode" in d:
            fitted=d.query("mode=='fitted'")
            assert fitted.flag3.all()==(fraction==.75) and not fitted.flag4.all()
            d=d.query("mode=='integrated'")
        assert len(d)==100 and d.name.nunique()==50
        lum=d.max_Jy.clip(lower=0) if name!="map_fits" else d.max_Jy
        np.testing.assert_allclose((lum+5*d.scatter_Jy).clip(lower=0)/fraction,d.upper_Jy,rtol=2e-6)
        for freq,count in zip((3,4),pairs):
            flags=(d.upper_Jy<d[f"floor{freq}"])&(d[f"recovery{freq}"]>=.95)
            assert np.all(flags==d[f"flag{freq}"].values)
            assert flags.groupby(d.name).all().sum()==count
    tab=read("cold","checks").query("compact")
    assert len(tab)==33 and tab.ratio.between(.89,1.38).all()
    np.testing.assert_allclose(tab.measured_Jy/tab.psf_Jy,tab.ratio,rtol=2e-6)


def steady():
    stars=read("steady","limits").set_index("name")
    pairs=read("steady","pairs")
    for name,p in pairs.groupby("name"):
        times=pd.to_datetime(p.date,format="mixed")
        assert len(p)==2 and times.max()-times.min()>=pd.Timedelta(days=7)
        np.testing.assert_allclose(p.upper.max()/stars.loc[name,"mJy"]/.8,stars.loc[name,"flat"],rtol=1e-6)
    assert pairs.name.nunique()==31 and (stars.flat<.5).sum()==3


def flares():
    clock=read("../epoch","fits").query("mode=='joint' and band=='rv' and not elliptic").iloc[0]
    for prefix in ("","later_"):
        table=read("flares",prefix+"events")
        phase=((table.time-clock.epoch)/clock.period-clock.combined_W2+.5)%1-.5
        np.testing.assert_allclose(phase,table.phase,atol=2e-7)
        axes=read("flares",prefix+"axes")
        dot=abs((axes.axis_col*axes.col+axes.axis_row*axes.row)/axes.pixels)
        np.testing.assert_allclose(dot,np.cos(np.radians(axes.degrees)),atol=2e-7)
    a=read("flares","axes").query("corrected")
    weak=read("flares","weak").query("not pre")
    for sector,df in a.groupby("sector"):
        v=df.set_index("signal")[["col","row"]]
        prop=np.dot(v.loc["weak"],v.loc["strong"])/np.dot(v.loc["strong"],v.loc["strong"])
        np.testing.assert_allclose(prop,weak.query("sector==@sector").projection.iloc[0],rtol=2e-6)
    assert weak.n.sum()==7 and weak.projection.min()>.5
    later=read("flares","later_axes").query("corrected and signal=='first'")
    assert len(later)==3 and later.measurable.all() and max(later.degrees)<3.7
    assert (later.pixels>later.error95).all() and (later.pixels>.03).all()
    blend=read("flares","blend")
    assert blend.query("sector==19").east_max.max()<0<blend.query("sector==20").east_min.min()


def transfer():
    from math import factorial
    from scipy.optimize import linear_sum_assignment
    v=read("transfer","visits").query("case=='main' and scale_ratio>=1.01")
    e=read("transfer","events").query("cadence=='slow'")
    assert len(v)==12 and v.events.sum()==131 and abs(v.angle).max()<12.41
    count=1
    for name,g in v.groupby("name"):
        obs=[]
        count*=factorial(len(g))
        for visit in g.itertuples():
            rows=e[(e.sector==visit.sector)&(e.name==name)]
            p=np.average(rows[["col","row"]],weights=rows.weight,axis=0)
            np.testing.assert_allclose(p,[visit.col,visit.row],atol=1e-8)
            obs.append(p/np.linalg.norm(p))
        score=g[["axis_col","axis_row"]].values@np.stack(obs).T
        a,b=linear_sum_assignment(score,maximize=True)
        assert np.array_equal(a,b)
        # Excluding any diagonal assignment must decrease the optimum.
        for j in a:
            alt=score.copy()
            alt[j,j]=-100.
            ia,ib=linear_sum_assignment(alt,maximize=True)
            assert alt[ia,ib].sum()<np.trace(score)
    assert count==34560 and abs(read("transfer","scores").p.iloc[0]*count-1)<1e-8
    pair=read("transfer","pairs").query("case=='main'")
    assert len(pair)==57 and (pair["shift"]>0).sum()==30
    assert max(abs(np.log(pair.rise/pair.fall)))<=.05


def quadrature():
    q=read("quadrature","quadratures").query("case=='main' and channel=='along'")
    assert len(q)==5 and ((q.low99>0)|(q.high99<0)).sum()==4
    np.testing.assert_allclose(q.C*q.B*q.q_minus_p/(q.C**2+q.S**2),q.H,rtol=2e-7)
    a=read("quadrature","astrometry").query("channel=='along'")
    assert (a.corrected<0).all() and (abs(a.H)>a.double_bound).sum()==4
    np.testing.assert_allclose(a.H-a.orbit_H,a.H_after,rtol=2e-7)
    assert (read("quadrature","planck").relative>0).all()
    photos=read("quadrature","field")
    for case in ("mean","displaced"):
        inject=photos[photos.case==case]
        assert len(inject)==20 and inject.exceeds.sum()==1 and inject.longer.sum()==1
        assert np.all(inject.exceeds==(abs(inject.along)>=abs(inject.target)))
    assert photos[photos.case=="planted"].same_half.sum()==19
    grid=read("quadrature","nearby")
    assert len(grid)==15 and grid.ratio.min()>.48
    sky=read("quadrature","blend").query("case=='main' and scale==1")
    diff=abs((sky.PA-106+90)%180-90)
    assert (diff<=sky.halfwidth).all()
    np.testing.assert_allclose(sky.length,np.hypot(sky.east,sky.north),rtol=1e-7)
    w=read("quadrature","common")
    assert len(w)==20 and w.feasible.all() and w.max_cover.max()<.67
    for temp in (2600,3000):
        norm=np.hypot(w[f"cx{temp}"],w[f"sy{temp}"])
        assert (norm<=w[f"cover{temp}"]+1e-8).all()
        assert (w.groupby(["mode","flare"])[f"cover{temp}"].nunique()==1).all()
    np.testing.assert_allclose(w.radius_equiv**2*w.T_eff**4,.29**2*3220**4,rtol=1e-6)


def surfaces():
    obs=read("quadrature","quadratures").query("case=='main' and channel=='along'").set_index("sector")
    shifts=read("quadrature","astrometry").query("channel=='along'").set_index("sector")
    grid=read("quadrature","basis")
    table=read("quadrature","coverage")
    maps=read("quadrature","maps")
    keys=["atmosphere","populations","flare","reference_shift_nm"]
    for tags,parts in maps.groupby(keys):
        atm,count,flare,delta=tags
        fit=table.set_index(keys).loc[tags]
        basis=grid[grid.atmosphere==atm]
        star=basis.iloc[0]
        ref=star.moment+delta
        width=ref-star[f"hot{flare}"]
        assert fit.outer<=fit.inner and 0<fit.inner<1
        for sec,g in parts.groupby("sector"):
            assert len(g)==count and set(parts.sector)==set(obs.index)
            co=g.cover.values
            vectors=g[["cosine","sine"]].values
            assert np.all(np.linalg.norm(vectors,axis=1)<co+1e-7)
            assert np.linalg.norm(vectors.sum(axis=0))+co.sum()<=1+1e-7
            np.testing.assert_allclose(co.sum(),fit.inner,atol=1e-8)
            cool=basis.set_index("temperature").loc[g.temperature.values]
            mix=np.r_[1-co.sum(),co]
            temp=np.r_[star.temperature,g.temperature.values].astype(float)
            teff=(mix@temp**4)**.25
            np.testing.assert_allclose(teff,fit.T_eff,rtol=1e-8)
            r=obs.loc[sec]
            ast=shifts.loc[sec]
            a=r.B/.003106
            mean=1-co.sum()+co@cool.flux.values
            area=a*.97/mean
            moments=["dip_flux","dip_moment"]
            dip=cool[moments].values-star[moments].values.astype(float)
            raw=area*dip.T@vectors
            effects=["velocity","velocity_moment"]
            beta=basis.set_index("temperature").loc[temp,effects].values
            wd=basis.iloc[-1][effects].values.astype(float)
            raw[:,1]+=(125.877/299792.458)*(area*(mix@beta)-a*.03*(.27/.804)*wd)
            nominal=[r.C*ast.p_relative,(r.S-r.B)*ast.p_relative+r.B*ast.q_relative]
            np.testing.assert_allclose(raw[0],[r.C,r.S],atol=1e-7)
            np.testing.assert_allclose((ref*raw[0]-raw[1])/width,nominal,atol=1e-7)


def spectra():
    q=read("quadrature","spectral")
    for d in (q,read("quadrature","alternate")):
        np.testing.assert_allclose(d.relative,(d.deficit_nm-d.boost_nm)/(d.star_nm-d.hot_nm),atol=5e-8)
        np.testing.assert_allclose(d.relative,d.q-d.p,atol=1e-8)
    earlier=read("../tides","passbands").query("band=='TESS'").iloc[1]
    expected={"blackbody":earlier.b_planck,"PHOENIX":earlier.b_phoenix,
              "XP_planck_fixed":earlier.b_xp_planck,"XP_flat_fixed":earlier.b_xp_flat}
    for model,ref in expected.items():
        np.testing.assert_allclose(q[q.input==model].M_coefficient,ref,rtol=3e-4)
    phx=q[q.input=="PHOENIX"]
    assert np.all((phx.relative<0)==(phx.spot==3000))
    real=read("quadrature","empirical")
    assert len(real)==6 and real.feasible.all() and real.total.between(.31,.36).all()
    np.testing.assert_allclose(real.cover2600+real.cover3000,real.total,atol=1e-8)
    for r in real.itertuples():
        measured=q[q.input==r.input+"_fixed"]
        assert len(measured)==6 and abs(measured.star_nm.mean()-r.mean_nm)<.002
        assert abs(measured.beam_ppm.mean()-r.beam_ppm)<.02
    draws=read("quadrature","boot")
    drop=read("quadrature","delete")
    assert len(draws)==2 and len(drop)==48 and drop.valid.all()
    assert (draws.physical==2048).all() and (draws.below_half==2048).all()
    d=read("quadrature","coverage").query("atmosphere=='PHOENIX' and populations==2 and reference_shift_nm==0")
    assert np.all(draws.central.values>=d.outer.values-1e-7)
    assert np.all(draws.central.values<=d.inner.values+1e-7)


if __name__=="__main__":
    for folder in ("radio","pixels"):
        subprocess.run([sys.executable,"verify.py"],cwd=ROOT/folder,check=True)
    for check in (spiders,cold,planck,steady,flares,transfer,quadrature,surfaces,spectra):
        check()
        print(check.__name__,"passed")
