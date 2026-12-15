"""Energetics of an illustrative wind-fed white dwarf in LHS 1817."""
import json
import numpy as np
import pandas as pd
from astropy import constants as c
from retrieve import ROOT

P = .30992678 * 86400
MM = .27
RM = .29 * c.R_sun.value
LM = .008 * c.L_sun.value
D_PC = 16.28
GM = c.GM_sun.value
RATE = c.M_sun.value / 31557600
KEV = 1e3*c.e.si.value
# The exact bandpass calculation and coefficients are released in ../magnetic.
BANDS = json.loads((ROOT.parent / "magnetic" / "physics.json").read_text())["energy"]
IR = BANDS["min_combined_W"]
F0 = IR/(4*np.pi*(D_PC*c.pc.value)**2)
MASSES = [.50, .60, .64, 1.03, 1.11]


def roche(q):
    u = q**(1/3)
    return .49*u*u/(.6*u*u+np.log1p(u))


def system(m):
    # O'Brien et al. (2026) Table 3. Only the envelope and fiducial mass
    # are anchored. Intermediate gravities are illustrative interpolations.
    logg = np.interp(m,[.5,.6,1.11],[7.87,8.,8.80])
    rwd = np.sqrt(GM*m / (10**logg/100))
    potential = GM*m/rwd
    sep = (GM*(m+MM)*(P/(2*np.pi))**2)**(1/3)
    speed = 2*np.pi*sep/P
    inc = np.arcsin((.06321*(m+MM)**2/m**3)**(1/3))
    return dict(mass=m, logg=logg, R_WD_km=rwd/1000, separation_Rsun=sep/c.R_sun.value,
        inclination_deg=np.degrees(inc), V_orb_kms=speed/1000, V_esc_M_kms=np.sqrt(2*GM*MM/RM)/1000,
        RL_M_Rsun=sep*roche(MM/m)/c.R_sun.value, fill_M=RM/(sep*roche(MM/m)),
        RL_WD_over_a=roche(m/MM), potential_J_kg=potential, shock_keV=3*.62*c.m_p.value*potential/(8*KEV),
        scale_Msun_yr=IR/potential/RATE, WD_dipole_at_donor_G=5e6*(rwd/sep)**3)


def wind(star, speed_kms, cap, eta, beam):
    # For BHL we use a cold radial wind at speed v at the orbit, with the
    # relative orbital motion perpendicular. A sound speed reduces capture.
    v = speed_kms * 1000
    a = star["separation_Rsun"] * c.R_sun.value
    u = np.hypot(v, star["V_orb_kms"]*1000)
    racc = 2*GM*star["mass"]/u**2
    bhl = (racc/(2*a))**2 * u/v
    capture = bhl if cap is None else cap
    acc = star["scale_Msun_yr"]/(eta*beam)
    wind_rate = acc/capture
    # The isolated-star mechanical scale assumes the same speed at infinity.
    mech = wind_rate*RATE*(GM*MM/RM + .5*v*v)
    return dict(mass=star["mass"], model="cold_BHL" if cap is None else "assumed_capture",
                speed_kms=speed_kms, f_capture=capture, Racc_over_a=racc/a if cap is None else np.nan,
                Racc_over_RLwd=racc/a/star["RL_WD_over_a"] if cap is None else np.nan,
                eta=eta, beam=beam, accretion_Msun_yr=acc, wind_Msun_yr=wind_rate,
                mechanical_W=mech, mechanical_Lstar=mech/LM)


def ir_resample():
    # Keep pairs intact so calibration and waveform errors shared by the two
    # bands propagate coherently. Conditional on the original sinusoid model.
    v = pd.read_csv(ROOT.parent / "magnetic" / "scans_four.csv", dtype={"scan_id":str})
    d = v[(v.name=="LHS 1817") & (v.season==1)]
    b = d[d.band==2].merge(d[d.band==3], on="scan_id", suffixes=("2","3"))
    t = .5*(b.bjd2.values+b.bjd3.values)
    phase = (t-t.min())*2*np.pi/(P/86400)
    x = np.column_stack([np.ones(len(t)),np.cos(phase),np.sin(phase)])
    rng = np.random.default_rng(181707)
    k = rng.multinomial(len(t),np.full(len(t),1/len(t)),size=19999)
    k = k[(k>0).sum(axis=1)>=6]
    power = np.zeros(len(k))
    for j in (2,3):
        y, e = b[f"y_mJy{j}"].values, b[f"e_mJy{j}"].values
        xt = x.T * (k/e**2)[:,None,:]
        amp = np.linalg.norm(np.linalg.solve(xt @ x,(xt @ y)[:,:,None])[:,1:,0],axis=1)
        ref = np.linalg.norm(np.linalg.lstsq(x/e[:,None],y/e,rcond=None)[0][1:])
        power += BANDS[f"min_W{j}_W"] * amp/ref
    return dict(draws=len(k), power_W=IR, lower_W=np.quantile(power,.025),
                upper_W=np.quantile(power,.975), inferred_flux_cgs=F0*1e3)


if __name__ == "__main__":
    stars = [system(m) for m in MASSES]
    series = []
    for s in stars:
        for v,cap in [(300,None),(400,None),(600,None),(800,None),(600,.1),(600,.5),(600,1.)]:
            for eta in (.01,.1,.5,1.):
                for beam in (.5,1.,2.):
                    series.append(wind(s,v,cap,eta,beam))
    pd.DataFrame(stars).to_csv(ROOT / "binary.csv",index=False,float_format="%.9g")
    pd.DataFrame(series).to_csv(ROOT / "wind.csv",index=False,float_format="%.9g")
    boot = ir_resample()
    (ROOT / "infrared.json").write_text(json.dumps(boot,indent=2)+"\n",encoding="utf-8")
    print(boot)
    print(pd.DataFrame(stars)[["mass","R_WD_km","separation_Rsun","fill_M","shock_keV","WD_dipole_at_donor_G"]].round(4).to_string(index=False))
    print(pd.DataFrame(series).query("mass==.6 and eta==.1 and beam==1").to_string(index=False))
