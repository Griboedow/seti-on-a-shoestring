"""Sensitivity of the white dwarf G light ratio to Gaia passband changes."""
import io
import zipfile
import requests
import numpy as np
from fit import solve
from fit import data, DA, summarize, system_mags
from epochs import SCR

PATHS = {
    "e3": ("https://www.cosmos.esa.int/documents/29201/4226701/GaiaEDR3_passbands_zeropoints.zip/"
           "b03ab6ac-8b02-9850-7586-7dd7cdbc84c9?t=1603980987171"),
    "d4": "https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-passbands.zip",
}


def response(tag):
    path = SCR/(tag+".zip")
    if not path.exists():
        r = requests.get(PATHS[tag],timeout=(10,60))
        r.raise_for_status()
        path.write_bytes(r.content)
    return path


def read(key, band, zero):
    path = response(key)
    with zipfile.ZipFile(path) as z:
        def get(name):
            files = [f for f in z.namelist() if f.endswith("/"+name) and not f.startswith("__MAC")]
            assert len(files)==1
            return z.read(files[0])
        wave, p = np.loadtxt(io.BytesIO(get(band)), usecols=(0,1), unpack=True)
        zp = float(get(zero).split()[0 if key=="e3" else 1])
    p[p>1.] = 0.
    return wave,p,zp


def mag(response,t):
    # Only the change for the same WD SED matters. Unknown constants cancel.
    lam, p, zp = response
    photons = lam**-4 / np.expm1(1.43877688e7/lam/t)
    return zp - 2.5*np.log10(np.trapezoid(p*photons,lam))


def main():
    e3 = read("e3","passband.dat","zeropt.dat")
    da = DA()
    _,_,_,_,x,y,*_ = data()
    delta_system = system_mags("gaiadr4")[0]-system_mags()[0]
    results = []
    for version in ("3.4","3.5"):
        d4 = read("d4",f"ExtPhotSystemDR4_v{version}.txt",f"zeropt_v{version}.txt")
        for t in (6200,6674,7200):
            delta_wd = mag(d4,t)-mag(e3,t)
            scale = 10.**(.4*(delta_system-delta_wd))
            fit = solve(x,y,da,beta_scale=scale)[0]
            results.append(dict(version=version,temperature_K=t,wd_G4_minus_G3=delta_wd,
                                system_G4_minus_G3=delta_system,scale=scale,beta=fit["beta"],mass=fit["mass"]))
    summarize("passbands.csv",results)


if __name__=="__main__":
    main()
