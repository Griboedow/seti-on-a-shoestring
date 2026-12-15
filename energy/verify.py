"""Independent book-keeping checks on the two Swift measurements."""
from hashlib import sha256
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.optimize import brentq
from scipy.stats import poisson
from retrieve import CACHE, ROOT, SETS
from wind import F0, IR, KEV, RATE


def check_response(sub, version, off, temp, live):
    """Sum only the part of each grouped RMF entry overlapping channels 300–799."""
    r = fits.getdata(CACHE/f"swxpc0to12{sub}_{version}.rmf", "MATRIX")
    arf = fits.getdata(CACHE/f"swx{sub}_20010101v001.arf", "SPECRESP")
    a,b,c = map(float, fits.getdata(CACHE/"swxvign20010101v001.fits", 1)[0])
    count = 0.
    for i, row in enumerate(r):
        lo, hi = float(row["ENERG_LO"]), float(row["ENERG_HI"])
        energy = .5*(lo+hi)
        if energy < .3:
            continue
        start = 0
        efficiency = 0.
        values = row["MATRIX"].astype(float)
        for j in range(int(row["N_GRP"])):
            ch = int(np.atleast_1d(row["F_CHAN"])[j])
            n = int(np.atleast_1d(row["N_CHAN"])[j])
            left = max(300,ch)-ch
            right = min(800,ch+n)-ch
            if left < right:
                efficiency += sum(values[start+left:start+right])
            start += n
        area = float(arf["SPECRESP"][i]) * (1-(a*b**energy+c)*off**2)
        # Integrate the energy flux analytically in each bin and use the
        # bin center to convert the resulting energy into photon fluence.
        fraction = np.exp(-lo/temp) - np.exp(-hi/temp)
        count += 5*F0*fraction*efficiency*area*1e-4*live/(energy*KEV)
    return count


def main():
    for item in pd.read_csv(ROOT/"inputs.csv").itertuples():
        assert sha256((CACHE/item.file).read_bytes()).hexdigest() == item.sha256
    events = pd.read_csv(ROOT/"events.csv")
    sample = events[events.radius_px<=20]
    hard = sample[(sample.pi>=300)&(sample.pi<800)]
    soft = sample[(sample.pi>=30)&(sample.pi<300)]
    assert len(hard)==5 and (hard.year==2006).all()
    assert ((hard.radius_field_px<5)&(hard.radius_px>15)).sum()==4
    assert soft.groupby("year").size().to_dict()=={2006:77,2025:23}
    pos = pd.read_csv(ROOT/"positions.csv", dtype={"obs":str}).set_index("obs")
    limits = pd.read_csv(ROOT/"limits.csv", dtype={"obs":str})
    limits = limits[(limits.radius_px==20)&(limits.mass==.6)].set_index("obs")
    aper = pd.read_csv(ROOT/"apertures.csv", dtype={"obs":str})
    aper = aper[(aper.lo_keV==3)&(aper.radius_px==20)].set_index("obs")
    counts = 0.
    for obs,_,_,sub,version in SETS:
        check = check_response(sub,version,pos.loc[obs,"offaxis_arcmin"],
                               limits.loc[obs,"shock_keV"],aper.loc[obs,"effective_s"])
        assert abs(check/limits.loc[obs,"predicted_counts"]-1)<1e-5
        counts += check
    ul = brentq(lambda x: poisson.cdf(len(hard),x)-.05, 0, 100)
    assert np.isclose(5*ul/counts,limits.loc["combined","limit_ratio"],rtol=1e-5)
    stars = pd.read_csv(ROOT/"binary.csv").set_index("mass")
    w = pd.read_csv(ROOT/"wind.csv")
    output = (w.wind_Msun_yr*RATE*w.eta*w.beam*w.f_capture *
              w.mass.map(stars.potential_J_kg))
    assert np.allclose(output/IR,1.,rtol=1e-6)
    print(f"Verified all input hashes, {len(w)} wind models and both responses.")
    print(f"{len(hard)} hard photons, expected {counts:.5f}, upper limit {ul:.5f}.")


if __name__=="__main__":
    main()
